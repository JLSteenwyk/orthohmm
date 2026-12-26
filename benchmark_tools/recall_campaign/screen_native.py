"""R120. Reclassify only pairs inside the same reconciled root using alignment evidence."""
import argparse
import os
import time

import numpy as np

from common import REC,digest,write,timed
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache
from screen_islands import controls
from screen_conflicts import remove
from screen_inparalogs import addition


def policies(values,code,path,called):
    hit,margin,peer,cross,direct,recent,both=values.T
    weak=code==2 if called else code==3
    if called:
        for level in (0.,.025,.05,.1):
            clear=(cross>level)&(margin<-level)
            dominated=(margin<-level)&(peer<-level)
            yield f"swap_{level}",clear
            yield f"distant_{level}",dominated
            yield f"weak_swap_{level}",clear&weak
            yield f"weak_distant_{level}",dominated&weak
            yield f"conflict_{level}",clear&dominated
            yield f"weak_conflict_{level}",clear&dominated&weak
            yield f"both_{level}",(cross>level)&(both<-level)
            yield f"young_{level}",clear&(hit<np.exp(-path))
    else:
        for level in (0.,.025,.05,.1):
            leader=(margin>level)
            unique=leader&(peer>level)
            strict=direct>level
            younger=(recent>level)&(cross<-level)
            for key,v in (("direct",strict),("noconflict",leader&(cross<=0)),
                         ("unique",unique),("confirmed",strict&leader),
                         ("triple",strict&unique),("recent",younger),
                         ("age",younger&(hit>=np.exp(-path)))):
                yield f"{key}_{level}",v
                yield f"weak_{key}_{level}",v&weak


def run(d,dest,clock):
    with timed(clock,"load"):
        data=cache(d,"R119","evidence")
        keys=cache(d,"R083","phy")["keys"]
        before=controls(d)[-1]["phy"]
        old=[Outcome(r,pairs=keys) for r in d.refs]
    records=[]
    with timed(clock,"screen"):
        for prune in (True,False):
            mask=data["selected"]==prune
            ids=data["keys"][mask]
            sp=data["path"][d.sp[ids//d.n],d.sp[ids%d.n]]
            v=data["values"][mask]
            code=data["codes"][mask]
            operation=remove if prune else addition
            for tag,use in policies(v,code,sp,prune):
                t,cpu=time.monotonic(),time.process_time()
                altered=ids[use]
                for r,b,o in zip(d.refs,before,old):
                    out=operation(r,o,altered)
                    records.append(dict(mode="phy",experiment=("prune_" if prune else "rescue_")+tag,
                        endpoint=r.name,**out.summary,**out.change(b),affected=len(altered),
                        local_tp=out.summary["tp"]-o.summary["tp"],local_fp=out.summary["fp"]-o.summary["fp"],
                        wall_s=time.monotonic()-t,cpu_s=time.process_time()-cpu))
    table(dest/"scores.tsv",records)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),source="R119,R083",files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"setup"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
