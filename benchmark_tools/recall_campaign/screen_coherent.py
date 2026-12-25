"""R031: reciprocal clusters with concordant length and strong copy-specific evidence."""
import argparse
import os
import time

import numpy as np
from common import REC,digest,read,timed,write
from core_repair import islands,Rule
from reference import Dataset
from report import table
from screen_islands import controls,score_additions


def policies():
    for density in (.5,.75,1.):
        for gap in (0.,.05,.15,.25):
            for copy,coherence in ((0.,0.),(0.,.5),(0.,.75),(0.,.9),(-np.inf,.75),(.15,.75)):
                label="d%02dg%02dc%sl%02d"%(round(100*density),round(100*gap),
                       "N" if copy<0 else round(100*copy),round(100*coherence))
                yield Rule(label, floor=1., gap=gap, copy=copy, density=density),coherence


def identical(genes,sp,x,y,weights,ratio,rule,coherence):
    pre,free=genes
    use=ratio>=coherence
    return islands(sp,pre,free,x[use],y[use],weights[use],rule)


def seed_evidence(d):
    required=REC/f"results/R009-{d.name}"
    if digest(required/"edges.npz")!=read(required/"verified.json")["files"]["edges.npz"]:
        raise ValueError("Changed RBH data")
    e=np.load(required/"edges.npz")
    lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
    x,y=e["x"],e["y"]
    ratio=np.minimum(lengths[x],lengths[y])/np.maximum(lengths[x],lengths[y])
    return x,y,e["evidence"],ratio


def run(d,clock,dest):
    with timed(clock,"prepare"):
        pre,seq,can,phy,before=controls(d)
        x,y,w,ratio=seed_evidence(d)
    with timed(clock,"policies"):
        rows=[]
        for rule,length in policies():
            t,c=time.monotonic(),time.process_time()
            groups=identical((pre,can),d.sp,x,y,w,ratio,rule,length)
            outcomes=list(score_additions(d,"phy",rule.name,groups,before["phy"],phy,
                                       time.monotonic()-t,time.process_time()-c))
            rows.extend(outcomes)
            print(rule.name,[(r["added_tp"],r["added_fp"]) for r in outcomes],flush=True)
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
               code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"data"):
        d=Dataset(args.dataset)
    run(d,clock,dest)
