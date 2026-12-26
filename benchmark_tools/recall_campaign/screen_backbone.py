"""R090. Conservative reciprocal-component split after complementary joins."""
import argparse
import os
import time
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
import backbone as bb
from common import REC,write,digest,timed
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache
from screen_islands import controls
from screen_bridge import get_hits
from screen_sparse import read_extra


def run(d,dest,clock):
    with timed(clock,"data"):
        _,seq,_,_,base=controls(d)
        g=cache(d,"R083","seq")["groups"]
        previous=[Outcome(r,groups=g) for r in d.refs]
        n=int(np.count_nonzero(np.bincount(g)))
        extra=read_extra(d,"R053")
        h=bb.rec.leaders(d.sp,get_hits(d),tuple(extra[k] for k in ("x","y","score")))
    with timed(clock,"backbone"):
        edges=bb.backbone(g,d.sp,h)
        np.savez(dest/"edges.npz",x=edges[0],y=edges[1],gap=edges[2])
    rows=[]
    with timed(clock,"screen"):
        t,c=time.monotonic(),time.process_time()
        for name,candidate in bb.choices(g,d.sp,h,edges):
            count=int(np.count_nonzero(np.bincount(candidate)))-n
            pull=[]
            for r,b,prior in zip(d.refs,base["seq"],previous):
                after=Outcome(r,groups=candidate)
                step=after.change(prior)
                if step["added_tp"] or step["added_fp"]:
                    raise ValueError("New calls in split-only screen")
                pull.append((step["lost_tp"],step["removed_fp"]))
                rows.append(dict(mode="seq",experiment=name,endpoint=r.name,**after.summary,**after.change(b),
                       more_groups=count,pruned_tp=step["lost_tp"],pruned_fp=step["removed_fp"],
                       step_f=step["delta_f1"],wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
            print(name,count,pull,flush=True)
            t,c=time.monotonic(),time.process_time()
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),policy=digest(bb.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
