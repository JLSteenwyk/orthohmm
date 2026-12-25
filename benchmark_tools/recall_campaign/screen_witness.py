"""R029-030. Screen conflicting reciprocal witnesses, on old and restored tree pairs separately."""
import argparse
import os
import resource
import time

import numpy as np

from common import REC, digest, read, timed, write
from reference import Dataset
from report import table
from scores import Outcome
from score_shadow import validated
from screen_bridge import get_hits
from screen_conflicts import remove
from screen_inparalogs import addition
from stages import checked
from witnesses import compute, vetoes, accept


def score(d,dest,clock,mode):
    with timed(clock,"prepare"):
        tree=checked(REC/"results/R004-qfo","layers.npz","sha")
        native=tree["keys"][tree["retained"]]
        if mode=="native":
            high=tree["codes"][tree["retained"]]!=2
            keys=native
        else:
            new=validated(REC/f"results/{mode}-qfo")
            keys,high=new["pairs"],new["high"]
        del tree
        before=[Outcome(r,pairs=native) for r in d.refs]
        h=get_hits(d)
    with timed(clock,"compute"):
        counts,best=compute(keys,d.sp,h)
        np.savez(dest/"witness.npz",keys=keys,counts=counts,best=best,high=high)
    with timed(clock,"trial"):
        rows=[]
        base=mode=="native"
        rules=vetoes(counts,best,~high) if base else accept(counts,best,high)
        for i,(label,mask) in enumerate(rules):
            wall,cpu=time.monotonic(),time.process_time()
            changed=keys[mask]
            results=[(remove if base else addition)(ref,old,changed) for ref,old in zip(d.refs,before)]
            wall,cpu=time.monotonic()-wall,time.process_time()-cpu
            tally=[]
            for r,old,new in zip(d.refs,before,results):
                delta=new.change(old)
                if i==0:
                    actual=Outcome(r,pairs=native[~mask] if base else np.union1d(native,changed))
                    assert new.fp==actual.fp and np.array_equal(new.pred,actual.pred)
                tally.append((delta["lost_tp"]+delta["added_tp"],delta["removed_fp"]+delta["added_fp"]))
                rows.append(dict(experiment=label,mode="phy",endpoint=r.name,**new.summary,**delta,
                    changed=len(changed),wall_s=wall,cpu_s=cpu,process_hwm_kib=resource.getrusage(0).ru_maxrss))
            print(label,len(changed),tally,flush=True)
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
          source=mode,script=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    p.add_argument("--source",default="native")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"load"):
        d=Dataset("qfo")
    score(d,dest,clock,args.source)
