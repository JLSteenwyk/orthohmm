"""R046. Adaptive search handoff for intact candidate components."""
import argparse
import os
import time
import numpy as np

from adaptive_join import adaptive,features,designs
from common import REC,digest,timed,write
from reference import Dataset
from report import table
from screen_graft import plus
from screen_combine import cache
from screen_islands import controls
from scope import composition
from scores import Outcome


def run(d,dest,clock,source,amount):
    with timed(clock,"base"):
        pre,seq,can,groups,before=controls(d)
        size,rich,high,masks=composition(groups,d.sp)
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        data=cache(d,source,f"phy{amount}")
        values=features(groups,size,rich,high,data,lengths)
    rows=[]
    with timed(clock,"rules"):
        for rule in designs():
            w,c=time.monotonic(),time.process_time()
            new,changed,n,delta=adaptive(groups,masks,size,data,values,rule)
            w,c=time.monotonic()-w,time.process_time()-c
            changes=[]
            for r,base in zip(d.refs,before["phy"]):
                proposed=plus(r,base,groups,new,changed) if r.qfo else Outcome(r,groups=new)
                diff=proposed.change(base)
                if diff["lost_tp"] or diff["removed_fp"]:
                    raise ValueError("Lost a prior call")
                changes.append((diff["added_tp"],diff["added_fp"]))
                rows.append(dict(experiment=rule.name,mode="phy",endpoint=r.name,**proposed.summary,
                    **diff,new_pairs=n,affected=int(changed.sum()),group_delta=-delta,wall_s=w,cpu_s=c))
            print(rule.name,n,changes,flush=True)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),source=source,amount=amount,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--source",default="R026")
    p.add_argument("--amount",type=int,default=3)
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"load"):
        d=Dataset(args.dataset)
    run(d,dest,clock,args.source,args.amount)
