"""Counterfactual pair filtering only; membership is unaffected."""
import argparse
import os
import resource
import time

import numpy as np

from common import REC,digest,timed,write
from conflicts import discordance, flagged, options
from reference import Dataset, contains
from report import table
from scores import Outcome
from screen_bridge import get_hits
from stages import checked


def remove(ref, before, dropped):
    pred=before.pred & ~contains(dropped,ref.keys)
    if ref.macro:
        return Outcome(ref,pred=pred)
    keys=sorted(before.fp)
    lost=contains(dropped,np.array([x*ref.n+y for x,y in keys],np.int64))
    return Outcome(ref,pred=pred,fp={k for k,b in zip(keys,lost) if not b})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset",choices=["qfo"])
    parser.add_argument("run")
    args=parser.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"load"):
        d=Dataset(args.dataset)
        can=d.groups("candidate")
        tree=checked(REC/"results/R004-qfo","layers.npz","sha")
        keys=tree["keys"][tree["retained"]]
        low=tree["codes"][tree["retained"]]==2
        del tree
        original=[Outcome(r,pairs=keys) for r in d.refs]
        h=get_hits(d)
    with timed(clock,"discordance"):
        values=discordance(keys,can,d.sp,h)
        np.savez(dest/"features.npz",keys=keys,low=low,**values)
    with timed(clock,"scores"):
        rows=[]
        for rule in options():
            w,c=time.monotonic(),time.process_time()
            veto=flagged(values,low,rule)
            drops=keys[veto]
            w,c=time.monotonic()-w,time.process_time()-c
            counts=[]
            for r,base in zip(d.refs,original):
                after=remove(r,base,drops)
                row=after.change(base)
                counts.append((row["lost_tp"],row["removed_fp"]))
                rows.append(dict(experiment=rule.name,mode="phy",endpoint=r.name,**after.summary,**row,
                                 removed=len(drops),wall_s=w,cpu_s=c,process_hwm_kib=resource.getrusage(0).ru_maxrss))
                if rule.name=="both_25":
                    actual=Outcome(r,pairs=keys[~veto])
                    if actual.fp!=after.fp or not np.array_equal(actual.pred,after.pred):
                        raise ValueError("Incremental removal mismatch")
            print(rule.name,len(drops),counts,flush=True)
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        script=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))
