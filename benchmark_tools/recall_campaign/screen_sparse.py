"""R026: disjoint joins conditional on a small, independent HMM search."""
import argparse
import os
import resource
import time

import numpy as np

from common import REC, digest, read, timed, write
from bridge import composition, direct
from screen_bridge import get_hits
from screen_graft import plus, mapping, locations
from screen_islands import controls
from screen_support import coalesce, Support
from reference import Dataset
from report import table
from scores import Outcome


def tests():
    for name,kwargs in (("margin",dict(copy=0.)),("mutual",dict(mutual=True)),("either",{})):
        for mode,option in (("base",{}),("similar",dict(length=.5,burden=3.)),
                            ("matched",dict(length=.75)),("short",dict(length=.5,cap=50)),
                            ("broad",dict(density=.5)),("quality",dict(density=.25,length=.5)),
                            ("many",dict(density=.5,length=.5)),("specific",dict(gap=.3,length=.5)),
                            ("selected",dict(length=.65,burden=3.,gap=.25)),
                            ("strong",dict(gap=.25,length=.75,density=.25)),
                            ("restricted",dict(length=.5,burden=2.))):
            yield Support(name+"_"+mode,**kwargs,**option)


def augment(data,h,limit):
    keep=data["representative"]<limit
    return tuple(np.concatenate((a,data[k][keep])) for k,a in zip(("x","y","score"),h))


def read_extra(d,run):
    p=REC/f"results/{run}-{d.name}"
    if digest(p/"novel.npz")!=read(p/"verified.json")["files"]["novel.npz"]:
        raise AssertionError("Secondary HMM search changed")
    return dict(np.load(p/"novel.npz"))


def new_edges(d,groups,pre,can,h,mode):
    data=direct(groups,pre,d.sp,h,allow_multiple=True)
    if mode=="phy":
        full=(np.bincount(can)[can]==np.bincount(groups)[groups])
        use=full[data["x"]]&full[data["y"]]
        data={k:v[use] for k,v in data.items()}
    return data


def supplement(d,source):
    base=read_extra(d,source)
    if source in ("R025","R052","R053"):
        return base,(1,3)
    earlier_run={"R042":"R025","R061":"R053"}.get(source)
    if not earlier_run:
        raise ValueError("Unrecognized extension")
    earlier=read_extra(d,earlier_run)
    if np.any(earlier["representative"]>=3) or np.any(base["representative"]<3):
        raise ValueError("Unexpected pilot coverage")
    if np.intersect1d(earlier["x"],base["x"]).size:
        raise ValueError("Overlapping query sets")
    return {k:np.concatenate([earlier[k],base[k]]) for k in base},(4,5)


def run(d,dest,clock,source):
    with timed(clock,"base"):
        pre,seq,can,phy,before=controls(d)
        lca=mapping(d)
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        h=get_hits(d)
        sparse,amounts=supplement(d,source)
    rows=[]
    for amount in amounts:
        with timed(clock,f"extra{amount}"):
            union=augment(sparse,h,amount)
        for mode,groups in (("seq",seq),("phy",phy)):
            tag=mode+str(amount)
            with timed(clock,tag+"_edges"):
                size,rich,high,mask=composition(groups,d.sp)
                loc=locations(groups,d.sp,len(size),lca)
                data=new_edges(d,groups,pre,can,union,mode)
                np.savez(dest/f"{tag}.npz",**data)
                print(tag,len(data["x"]),int(data["reciprocal"].sum()))
            with timed(clock,tag+"_trials"):
                for rule in tests():
                    w,c=time.monotonic(),time.process_time()
                    new,changed,n,delta=coalesce(groups,mask,size,rich,data,lengths,rule,loc,lca)
                    w,c=time.monotonic()-w,time.process_time()-c
                    results=[]
                    for r,base in zip(d.refs,before[mode]):
                        after=plus(r,base,groups,new,changed) if r.qfo and mode=="phy" else Outcome(r,groups=new)
                        diff=after.change(base)
                        if diff["lost_tp"] or diff["removed_fp"]:
                            raise ValueError("Lost a prior call")
                        results.append((diff["added_tp"],diff["added_fp"]))
                        rows.append(dict(experiment=str(amount)+"_"+rule.name,mode=mode,endpoint=r.name,
                            **after.summary,**diff,new_pairs=n,affected=int(changed.sum()),group_delta=-delta,
                            wall_s=w,cpu_s=c,process_hwm_kib=resource.getrusage(0).ru_maxrss))
                    print(tag,rule.name,n,results,flush=True)
        del union
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        source=source,script=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--source",default="R025")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"inputs"):
        d=Dataset(args.dataset)
    run(d,dest,clock,args.source)
