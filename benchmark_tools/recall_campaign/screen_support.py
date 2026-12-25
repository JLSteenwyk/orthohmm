"""R020: require broad support across disjoint multi-copy families."""
import argparse
from dataclasses import dataclass
import os
import resource
import time

import numpy as np

from common import REC, digest, read, timed, write
from bridge import composition, unite
from reference import Dataset
from report import table
from scores import Outcome
from screen_graft import plus, mapping, locations
from screen_islands import controls


@dataclass(frozen=True)
class Support:
    name:str
    gap:float=.15
    copy:float=-np.inf
    mutual:bool=False
    length:float=0.
    density:float=0.
    sides:float=0.
    burden:float=np.inf
    coherent:float=0.
    only_pair:bool=False
    cap:int=200
    singletons:bool=False


def coalesce(groups,mask,size,rich,data,lengths,rule,loc=None,lca=None):
    x,y=data["x"],data["y"]
    keep=(data["gap"]>=rule.gap)&(data["copy"]>=rule.copy)
    if not rule.singletons:
        keep&=~data["split"]
    if rule.mutual:
        keep&=data["reciprocal"]
    if rule.length:
        keep&=np.minimum(lengths[x],lengths[y])>=rule.length*np.maximum(lengths[x],lengths[y])
    if not keep.any():
        return groups,np.zeros(len(groups),bool),0,0
    weight=data["score"]*(1.+data["gap"])*(1.+data["reciprocal"])
    ix=np.flatnonzero(keep)
    ix=ix[np.argsort(data["pair"][ix],kind="stable")]
    key=data["pair"][ix]
    keys,start,cnt=np.unique(key,return_index=True,return_counts=True)
    a,b=np.divmod(keys,len(size))
    w=np.add.reduceat(weight[ix],start)
    area=size[a]*size[b]
    strength=w/np.sqrt(area)
    ok=(cnt>=rule.density*np.sqrt(area))&((size[a]+size[b])<=rule.burden*(rich[a]+rich[b]))
    if rule.sides:
        for members,extent in ((np.where(groups[x[ix]]==a.repeat(cnt),x[ix],y[ix]),size[a]),
                               (np.where(groups[x[ix]]==b.repeat(cnt),x[ix],y[ix]),size[b])):
            first=np.unique(np.rec.fromarrays([key,members]),return_index=True)[1]
            connected=np.zeros(len(key),np.int32)
            connected[first]=1
            ok&=np.add.reduceat(connected,start)>=rule.sides*extent
    if rule.coherent:
        if loc is None or lca is None:
            raise ValueError("Requires a species backbone")
        parent=lca[loc[a],loc[b]]
        clean=(parent!=loc[a])&(parent!=loc[b])
        ok&=clean|(cnt>=rule.coherent*np.sqrt(area))
    ix=np.flatnonzero(ok)
    ix=ix[np.lexsort((b[ix],a[ix],-strength[ix]))]
    roots,changed,pairs=unite(a[ix],b[ix],size,mask,rule.only_pair,None,None,rule.cap)
    return roots[groups],changed[groups],pairs,int((roots!=np.arange(len(roots))).sum())


def families():
    for name,opts in (("margin",dict(copy=0.)),("mutual",dict(mutual=True)),("either",{})):
        for tag,changes in (("base",{}),("burden2",dict(burden=2)),("burden3",dict(burden=3)),
                            ("broad",dict(density=.5)),("broad2",dict(density=1.)),
                            ("fraction",dict(sides=.25)),("half",dict(sides=.5)),
                            ("length",dict(length=.5)),("matched",dict(length=.75)),
                            ("similar",dict(length=.5,burden=3)),("quality",dict(density=.25,length=.5)),
                            ("many",dict(density=.5,length=.5)),("distant",dict(coherent=.5)),
                            ("distant2",dict(coherent=1.)),("pair",dict(only_pair=True,density=.25)),
                            ("medium",dict(cap=50)),("short",dict(cap=25)),
                            ("specific",dict(gap=.3,length=.5)),("breadth",dict(gap=.25,burden=2)),
                            ("mixed",dict(density=.25,burden=3,cap=60))):
            yield Support(name+"_"+tag,**opts,**changes)


def load(d,mode,extra):
    base=REC/f"results/R018{extra}-{d.name}"
    file=base/f"{mode}.npz"
    if digest(file)!=read(base/"verified.json")["files"][file.name]:
        raise ValueError("Changed direct evidence")
    return dict(np.load(file))


def run(d,mode,extra,clock,dest):
    with timed(clock,"input"):
        pre,seq,can,phy,before=controls(d)
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        groups=phy if mode=="phy" else seq
        lca=mapping(d) if mode=="phy" else None
        size,rich,high,mask=composition(groups,d.sp)
        loc=locations(groups,d.sp,len(size),lca) if mode=="phy" else None
        data=load(d,mode,extra)
    rows=[]
    with timed(clock,"trials"):
        for rule in families():
            if rule.coherent and mode=="seq":
                continue
            w,c=time.monotonic(),time.process_time()
            new,changed,n,delta=coalesce(groups,mask,size,rich,data,lengths,rule,loc,lca)
            w,c=time.monotonic()-w,time.process_time()-c
            results=[]
            for r,base in zip(d.refs,before[mode]):
                after=plus(r,base,groups,new,changed) if r.qfo and mode=="phy" else Outcome(r,groups=new)
                diff=after.change(base)
                if diff["lost_tp"] or diff["removed_fp"]:
                    raise ValueError("Lost existing call")
                results.append((diff["added_tp"],diff["added_fp"]))
                rows.append(dict(experiment=rule.name,mode=mode,endpoint=r.name,
                    **after.summary,**diff,new_pairs=n,affected=int(changed.sum()),group_delta=-delta,
                    wall_s=w,cpu_s=c,process_hwm_kib=resource.getrusage(0).ru_maxrss))
            print(mode,rule.name,n,results,flush=True)
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        extra=extra,script=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset")
    parser.add_argument("run")
    parser.add_argument("--mode",choices=["phy","seq"],default="phy")
    parser.add_argument("--extra",type=int,default=0)
    args=parser.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"data"):
        d=Dataset(args.dataset)
    run(d,args.mode,args.extra,clock,dest)
