"""R019: distinguish dispersed duplication from lineage-restricted duplicates."""
import argparse
import os
import resource
import time

import numpy as np

from common import REC,digest,read,timed,write
from balanced import choices
from reference import Dataset
from report import table
from scores import Outcome


def load(name):
    src=REC/f"results/R016-{name}"
    if digest(src/"tree.npz")!=read(src/"verified.json")["files"]["tree.npz"]:
        raise ValueError("Changed hierarchy")
    tree=dict(np.load(src/"tree.npz"))
    seq=np.load(REC/f"results/R001-{name}/seq.npy")
    return seq,tree


def screen(d,dest,variants,before,count,clock):
    rows=[]
    with timed(clock,"scores"):
        while True:
            w,c=time.monotonic(),time.process_time()
            try:
                name,g=next(variants)
            except StopIteration:
                break
            w,c=time.monotonic()-w,time.process_time()-c
            size=np.bincount(g)
            delta=int((size>0).sum())-count
            changes=[]
            for r,b in zip(d.refs,before):
                outcome=Outcome(r,groups=g)
                diff=outcome.change(b)
                changes.append((round(100*diff["delta_precision"],3),round(100*diff["delta_recall"],3)))
                rows.append(dict(experiment=name,mode="seq",endpoint=r.name,**outcome.summary,**diff,
                        group_delta=delta,singletons=int((size==1).sum()),wall_s=w,cpu_s=c,
                        process_hwm_kib=resource.getrusage(0).ru_maxrss))
            print(name,changes)
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        script=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset")
    parser.add_argument("run")
    args=parser.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"input"):
        d=Dataset(args.dataset)
        seq,t=load(d.name)
        before=[Outcome(r,groups=seq) for r in d.refs]
    screen(d,dest,choices(seq,t),before,len(np.unique(seq)),clock)
