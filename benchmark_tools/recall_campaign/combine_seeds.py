"""R071+. Ablate the query population and secondary seed channels before identical link decisions."""
import argparse
import os
import time

import numpy as np
from orthohmm import recovery_evidence as impl
from common import REC,digest,timed,write
from reference import Dataset
from report import table
from screen_bridge import get_hits
from screen_graft import plus
from screen_islands import controls
from screen_sparse import read_extra
from joint import joins
from scope import composition
from scores import Outcome,group_stats
from competition import calibrate,links,assemble,proposals


def distinct(n,batches):
    x,y,s=[np.concatenate(data) for data in zip(*batches)]
    keys=x.astype(np.int64)*n+y
    labels,first,inverse=np.unique(keys,return_index=True,return_inverse=True)
    if not np.array_equal(s,s[first[inverse]]):
        raise ValueError("Incompatible HMM calibration")
    i=np.sort(first)
    return x[i],y[i],s[i]


def proposal(d,source):
    batch=[]
    for part in source:
        name,mode=part.split(":")
        z=read_extra(d,name)
        if name=="R011":
            use=z["rank"]<=int(mode)
        else:
            use=np.isin(z["representative"],list(map(int,mode)))
        batch.append(tuple(z[k][use] for k in ("x","y","score")))
    return distinct(d.n,batch)


def links_after(sp,h,pre,original,groups):
    size,rich,high,mask=composition(original,sp)
    table,_=impl.collect(sp,h,original,pre,size,mask)
    c,_,_,_=composition(groups,sp)
    same=size[original]==c[groups]
    choose=same[table.left]&same[table.right]
    x,y,score,gap,copy,mutual=[a[choose] for a in table]
    a,b=groups[x],groups[y]
    keys=np.minimum(a,b).astype(np.int64)*len(c)+np.maximum(a,b)
    return dict(x=x,y=y,score=score,gap=gap,copy=copy,reciprocal=mutual,pair=keys,
                split=np.zeros(len(x),bool),same=pre[x]==pre[y])


def choices(mode,groups,sp,data,lengths):
    yield from joins(groups,sp,data,lengths,mode)
    if mode=="phy":
        size,rich,high,masks=composition(groups,sp)
        z=calibrate(groups,size,rich,high,data,lengths)
        for p in proposals():
            if p.name in ("single_peer_0","simple_peer_0","single_specific_0",
                      "average_no_twin_0","average_mutual_0","low_ordinary_0",
                      "simple_ordinary_0","average_specific_0","full_ordinary_0","low_specific_0"):
                yield p.name,assemble(groups,size,masks,links(size,masks,data,z,p),p)[:2]


def run(d,dest,clock,source):
    with timed(clock,"input"):
        pre,seq,can,phy,before=controls(d)
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        extra=proposal(d,source)
    with timed(clock,"ranks"):
        h=impl.leaders(d.sp,get_hits(d),extra)
    rows=[]
    for mode,original,g in (("seq",seq,seq),("phy",can,phy)):
        with timed(clock,mode+"_edges"):
            data=links_after(d.sp,h,pre,original,g)
            np.savez(dest/(mode+"3.npz"),**data)
            n0=group_stats(g,d.sp)["cross_pairs"]
        with timed(clock,mode+"_trials"):
            w,c=time.monotonic(),time.process_time()
            for label,(new,changed) in choices(mode,g,d.sp,data,lengths):
                stats=group_stats(new,d.sp)
                n=stats["cross_pairs"]-n0
                counts=[]
                for r,base in zip(d.refs,before[mode]):
                    after=plus(r,base,g,new,changed) if r.qfo and mode=="phy" else Outcome(r,groups=new)
                    diff=after.change(base)
                    counts.append((diff["added_tp"],diff["added_fp"]))
                    rows.append(dict(experiment=label,mode=mode,endpoint=r.name,**after.summary,
                           **diff,new_pairs=n,**stats,wall_s=time.monotonic()-w,cpu_s=time.process_time()-c))
                print(mode,label,n,counts,flush=True)
                w,c=time.monotonic(),time.process_time()
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
          script=digest(__file__),app=digest(impl.__file__),sources=source,n=len(extra[0]),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("sources",nargs="+")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    run(d,dest,clock,args.sources)
