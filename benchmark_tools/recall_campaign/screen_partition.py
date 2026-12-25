"""R016: cluster-level paralog separation and recovery from isolated split groups."""
import argparse
import os
import resource
import time

import numpy as np

from common import REC,digest,timed,write
from partition import apply,hierarchy,variants
from reference import Dataset
from report import table
from scores import Outcome
from screen_bridge import get_hits


def screen(d,method,dest,extra,clock):
    base=REC/f"results/R001-{d.name}"
    seq,pre=[np.load(base/f"{key}.npy") for key in ("seq","pre_refine")]
    control=[Outcome(r,groups=seq) for r in d.refs]
    with timed(clock,"hierarchy"):
        tree=hierarchy(pre,seq,d.sp,get_hits(d,extra),method=method)
        np.savez(dest/"tree.npz",**tree)
    rows=[]
    with timed(clock,"trial"):
        count=int(np.unique(seq).size)
        for rule in variants():
            w,c=time.monotonic(),time.process_time()
            groups=apply(seq,tree,rule)
            w,c=time.monotonic()-w,time.process_time()-c
            size=np.bincount(groups)
            delta=int((size>0).sum())-count
            changes=[]
            for r,before in zip(d.refs,control):
                after=Outcome(r,groups=groups)
                row=after.change(before)
                changes.append((round(100*row["delta_precision"],3),round(100*row["delta_recall"],3)))
                rows.append(dict(experiment=rule.name,mode="seq",endpoint=r.name,**after.summary,**row,
                    group_delta=delta,singletons=int((size==1).sum()),wall_s=w,cpu_s=c,
                    process_hwm_kib=resource.getrusage(0).ru_maxrss))
            print(rule.name,changes,flush=True)
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        method=method,extra=extra,script=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset")
    parser.add_argument("run")
    parser.add_argument("--method",default="average")
    parser.add_argument("--extra",type=int,default=0)
    args=parser.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"data"):
        d=Dataset(args.dataset)
    screen(d,args.method,dest,args.extra,clock)
