"""R058. Reciprocal copy consistency screen."""
import argparse
import os
import time

from clades import policies,prep,assign
from common import REC,digest,timed,write
from reference import Dataset
from report import table
from screen_coherent import seed_evidence
from screen_islands import controls,score_additions


def run(d,dest,clock):
    with timed(clock,"prepare"):
        pre,seq,can,phy,before=controls(d)
        evidence=prep(d.sp,can,*seed_evidence(d))
    rows=[]
    with timed(clock,"screen"):
        for p in policies():
            t,c=time.monotonic(),time.process_time()
            groups=assign(evidence,p)
            result=list(score_additions(d,"phy",p.name,groups,before["phy"],phy,
                                       time.monotonic()-t,time.process_time()-c))
            print(p.name,[(r["added_tp"],r["added_fp"]) for r in result],flush=True)
            rows.extend(result)
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
          code=digest(__file__),method=digest(__file__.replace("screen_clades","clades")),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"load"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
