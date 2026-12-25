"""R038-9. Evaluate the ceiling of local guide rescue within isolated families."""
import argparse
import os
import time

import numpy as np

from common import REC,digest,timed,write
from guide_repair import guide,options
from reference import Dataset,packed
from report import table
from score_shadow import validated
from screen_bridge import get_hits
from screen_inparalogs import addition
from screen_islands import controls


def run(d,dest,clock,strategy):
    with timed(clock,"load"):
        pre,seq,can,phy,before=controls(d)
        e=np.load(REC/"results/R009-qfo/edges.npz")
        mutual=np.sort(packed(e["x"],e["y"],d.n))
        known=validated(REC/"results/R010-qfo")["pairs"]
        hits=get_hits(d)
    with timed(clock,"tree"):
        data=guide(pre,can,d.sp,hits,strategy)
        np.savez(dest/"guide.npz",**data)
        print(len(data["keys"]),flush=True)
    with timed(clock,"evaluate"):
        rows=[]
        for name,mask in options(data,mutual,known):
            t,c=time.monotonic(),time.process_time()
            keys=data["keys"][mask]
            results=[]
            for r,b in zip(d.refs,before["phy"]):
                after=addition(r,b,keys)
                changes=after.change(b)
                results.append((changes["added_tp"],changes["added_fp"]))
                rows.append(dict(experiment=name,mode="phy",endpoint=r.name,**after.summary,**changes,
                                 length=len(keys),wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
            print(name,len(keys),results,flush=True)
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        strategy=strategy,code=digest(__file__),files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    p.add_argument("strategy",choices=["direct","diffusion"])
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset("qfo")
    run(d,dest,clock,args.strategy)
