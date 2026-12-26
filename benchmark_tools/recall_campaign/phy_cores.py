"""R110: can replicated copy structure identify residual native pair errors?"""
import argparse
import os
import time

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
import backbone as bb
from common import REC,digest,timed,write
from reference import Dataset
from report import table
from screen_islands import controls
from screen_combine import cache
from screen_conflicts import remove
from screen_bridge import get_hits
from screen_sparse import read_extra
from scores import Outcome


def choices(g,sp,h):
    edges=bb.backbone(g,sp,h)
    for cutoff in (.0,.05,.15,.25):
        comp=bb.components(len(sp),*edges,cutoff)
        anchor,shared,taxa,size=bb.cores(g,sp,comp)
        for threshold in (2,3,5,8,10,15):
            for overlap in (.5,1.):
                new=bb.assign(sp,g,comp,anchor,shared,taxa,size,h,threshold,overlap,2)
                direct=new==comp+len(g)
                yield f"{cutoff}_{threshold}_{overlap}",new,direct


def run(d,dest,clock):
    with timed(clock,"input"):
        before=controls(d)[-1]["phy"]
        q=cache(d,"R083","phy")
        g,keys=q["groups"],q["keys"]
        x,y=np.divmod(keys.astype(np.int64),d.n)
        extra=read_extra(d,"R053")
        h=bb.rec.leaders(d.sp,get_hits(d),tuple(extra[k] for k in ("x","y","score")))
        current=[Outcome(r,pairs=keys) if r.qfo else Outcome(r,groups=g) for r in d.refs]
        n=np.count_nonzero(np.bincount(g))
    result=[]
    with timed(clock,"split"):
        start,cpu=time.monotonic(),time.process_time()
        for name,new,anchored in choices(g,d.sp,h):
            different=new[x]!=new[y]
            for policy in ("partition","direct"):
                if policy=="direct":
                    keep=different & anchored[x] & anchored[y]
                    groups=g
                else:
                    keep=different
                    groups=new
                lost=keys[keep]
                for r,b,old in zip(d.refs,before,current):
                    out=remove(r,old,lost) if r.qfo else Outcome(r,groups=groups)
                    diff=out.change(old)
                    if diff["added_tp"] or diff["added_fp"]:
                        raise ValueError("Pruning added predictions")
                    result.append(dict(experiment=policy+"_"+name,mode="phy",endpoint=r.name,
                        **out.summary,**out.change(b),pruned_tp=diff["lost_tp"],pruned_fp=diff["removed_fp"],
                        n_dropped=len(lost),n_splits=int(np.count_nonzero(np.bincount(groups))-n),
                        wall_s=time.monotonic()-start,cpu_s=time.process_time()-cpu))
            start,cpu=time.monotonic(),time.process_time()
    table(dest/"scores.tsv",result)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),source="R083,R053",files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"read"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
