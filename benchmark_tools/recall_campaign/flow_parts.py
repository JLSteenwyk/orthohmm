"""R218. Repartition shattered components by local Markov flow, before scoring."""
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
from common import HERE,REC,digest,read,timed,write
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache

INFLATION=(1.4,2.,3.)


def local_edges(pre,active,x,y,w):
    keep=active[x]&active[y]&(pre[x]==pre[y])&(x!=y)
    x,y=x[keep],y[keep]
    return np.minimum(x,y).astype(np.int64)*len(pre)+np.maximum(x,y),w[keep]


def collapse(parts,n):
    # Each block is undirected; duplicating a hit or direction must not change the graph.
    key,weight=map(np.concatenate,zip(*parts))
    if not len(key) or not np.isfinite(weight).all() or (weight<=0).any():
        raise ValueError("Invalid graph")
    order=np.argsort(key,kind="stable")
    keys,start=np.unique(key[order],return_index=True)
    x,y=np.divmod(keys,n)
    return x,y,np.maximum.reduceat(weight[order],start)


def network(pre,active,folder,checks):
    parts=[]
    for component in ("rbnh","expansion","last_singletons"):
        p=folder/(component+".npz")
        if digest(p)!=checks[p.name]:
            raise ValueError("Graph changed")
        data=np.load(p)
        parts.append(local_edges(pre,active,data["x"],data["y"],data["weight"]))
    return collapse(parts,len(pre))


def leaders(pre,active,h):
    # Reward a decisive lead over the second best hit to this target species.
    x=np.repeat(np.arange(len(pre),dtype=np.int32),np.diff(h["offset"]))
    y=h["target"]
    score,runner=h["score"],h["runner"]
    if (score<=0).any() or (runner>score).any() or (runner<0).any():
        raise ValueError("Invalid leader or runner")
    return collapse([local_edges(pre,active,x,y,2*score-runner)],len(pre))


def read_part(path,pre,active,nodes):
    labels=np.arange(len(pre),dtype=np.int32)
    seen=np.zeros(len(pre),bool)
    with path.open() as stream:
        for row in stream:
            genes=np.asarray(row.split(),np.int64)
            if (not len(genes) or np.any((genes<0)|(genes>=len(pre))) or np.unique(genes).size!=len(genes)
                    or seen[genes].any() or not active[genes].all() or np.unique(pre[genes]).size!=1):
                raise ValueError("Crossed parents, invalid or repeated member")
            labels[genes]=genes.min()
            seen[genes]=True
    if not np.array_equal(np.flatnonzero(seen),nodes):
        raise ValueError("Omitted nodes")
    return labels


def encode(graph,folder,key):
    x,y,w=graph
    f=folder/(key+".abc")
    with f.open("x") as stream:
        for a,b,v in zip(x,y,w,strict=True):
            stream.write(f"{a}\t{b}\t{float(v):.17g}\n")
    return f,np.unique(np.r_[x,y])


def diffuse(binary,graph,name,folder,pre,active,clock):
    with timed(clock,"encode_"+name):
        f,nodes=encode(graph,folder,name)
    labels={}
    for t in (*INFLATION,2.):
        key=f"{name}{t:g}"
        trial=key if key not in labels else key+"_repeat"
        out=folder/(trial+".out")
        with timed(clock,trial),(folder/(trial+".log")).open("x") as log:
            subprocess.run([binary,str(f),"--abc","-te","1","-I",str(t),"-o",str(out)],
                 check=True,stdout=log,stderr=subprocess.STDOUT)
            raw=read_part(out,pre,active,nodes)
            if key in labels and not np.array_equal(labels[key],raw):
                raise ValueError("Unstable MCL partition")
            labels[key]=raw
    return labels


def intersection(a,b):
    n=len(a)
    _,index,reverse=np.unique(a.astype(np.int64)*n+b,return_index=True,return_inverse=True)
    return index[reverse].astype(np.int32)


def sources(group,active,part):
    # Leave a recovered source untouched unless every gene stays in one block.
    n=len(group)
    lo=np.full(n,n,np.int32)
    hi=np.full(n,-1,np.int32)
    np.minimum.at(lo,group,np.where(active,part,-1))
    np.maximum.at(hi,group,np.where(active,part,-1))
    return {"unassigned":active&(np.bincount(group)[group]==1),
            "intact":active&(lo[group]==hi[group]),"all":active}


def capped(part,use,sp,cap):
    n=len(part)
    lo=np.full(n,n,np.int32)
    hi=np.full(n,-1,np.int32)
    np.minimum.at(lo,part[use],sp[use])
    np.maximum.at(hi,part[use],sp[use])
    sizes=np.bincount(part[use],minlength=n)
    enabled=(sizes<=cap)&(lo<hi)
    return use&enabled[part],sizes[enabled]


def upper(d,group,native,parts,active):
    endpoints=[(r,Outcome(r,pairs=native) if r.qfo else Outcome(r,groups=group)) for r in d.refs]
    for name,part in parts.items():
        for domain,usable in sources(group,active,part).items():
            for limit in (300,len(group)):
                keep,size=capped(part,usable,d.sp,limit)
                for r,base in endpoints:
                    missing=r.eligible&r.positive&~base.pred
                    pos=missing&keep[r.x]&keep[r.y]&(part[r.x]==part[r.y])
                    oracle=Outcome(r,pred=base.pred|pos,fp=base.fp)
                    yield dict(experiment=name,domain=domain,cap=limit,endpoint=r.name,
                         eligible=int(usable.sum()),genes=int(keep.sum()),blocks=len(size),largest=int(size.max(initial=0)),
                         potential=int(pos.sum()),total_missing=base.summary["fn"],unchanged_fp=base.summary["fp"],
                         max_recall=oracle.score[1],max_f1=oracle.score[2],max_gain=oracle.score[2]-base.score[2])


def run(name,folder):
    folder.mkdir()
    binary=Path(shutil.which(os.environ.get("MCL_BIN","mcl")))
    version=subprocess.check_output([binary,"--version"],text=True).splitlines()[0]
    if version!="mcl 22-282":
        raise ValueError("Use the registered MCL release")
    clock={}
    with timed(clock,"input"):
        base=REC/f"results/R001-{name}"
        checks=read(base/"replay.json")["files"]
        if digest(base/"pre_refine.npy")!=checks["pre_refine.npy"]:
            raise ValueError("Changed Leiden input")
        pre=np.load(base/"pre_refine.npy")
        d=Dataset(name)
        can=d.groups("candidate")
        active=(np.bincount(can)[can]==1)&(np.bincount(pre)[pre]>1)
        old=cache(d,"R135","phy")
    with timed(clock,"G_graph"):
        g=network(pre,active,base,checks)
    parts=diffuse(binary,g,"G",folder,pre,active,clock)
    with timed(clock,"H_graph"):
        h=leaders(pre,active,cache(d,"R201","prior"))
    parts.update(diffuse(binary,h,"H",folder,pre,active,clock))
    with timed(clock,"consensus"):
        for t in INFLATION:
            parts[f"C{t:g}"]=intersection(parts[f"G{t:g}"],parts[f"H{t:g}"])
        np.savez_compressed(folder/"parts.npz",shattered=active,**parts)
    with timed(clock,"upper"):
        table(folder/"upper.tsv",list(upper(d,old["groups"],old["keys"],parts,active)))
    write(folder/"verified.json",dict(dataset=name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),mcl=version,binary=digest(binary),G=len(g[0]),H=len(h[0]),
          files={p.name:digest(p) for p in folder.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
