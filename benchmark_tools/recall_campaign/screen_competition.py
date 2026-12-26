"""R065+. Determine whether cross-copy ambiguity or weak orphan links explain precision losses."""
import argparse
import os
import time

import numpy as np
from common import REC,digest,timed,write
from reference import Dataset
from report import table
from screen_combine import cache
from screen_graft import plus
from screen_islands import controls
from scores import Outcome
from scope import composition
from competition import calibrate,links,assemble,proposals


def run(d,dest,clock,source,amount):
    with timed(clock,"base"):
        pre,seq,can,g,before=controls(d)
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        size,rich,high,masks=composition(g,d.sp)
        data=cache(d,source,"phy"+str(amount))
        z=calibrate(g,size,rich,high,data,lengths)
    rows=[]
    with timed(clock,"screen"):
        for p in proposals():
            w,c=time.monotonic(),time.process_time()
            edges=links(size,masks,data,z,p)
            new,changed,n,delta=assemble(g,size,masks,edges,p)
            results=[]
            for ref,base in zip(d.refs,before["phy"]):
                predicted=plus(ref,base,g,new,changed) if ref.qfo else Outcome(ref,groups=new)
                diff=predicted.change(base)
                results.append((diff["added_tp"],diff["added_fp"]))
                rows.append(dict(experiment=p.name,mode="phy",endpoint=ref.name,**predicted.summary,
                         **diff,new_pairs=n,affected=int(changed.sum()),group_delta=-delta,
                         wall_s=time.monotonic()-w,cpu_s=time.process_time()-c))
            print(p.name,results,flush=True)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
          script=digest(__file__),code=digest(__file__.replace("screen_competition","competition")),
          source=source,amount=amount,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--source",default="R043")
    p.add_argument("--amount",default=5,type=int)
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    run(d,dest,clock,args.source,args.amount)
