"""Controlled R207 alternatives with competitive candidate checks."""
import os
import sys
import time
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden

from common import REC,digest,write,timed
from reference import Dataset
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score
from stress_cli import validate
from teacher_fit import OPTIONS
import teacher_merge as model
import teacher_votes as vote


def proposals(g,sp,predictions):
    todo=~predictions["prior"]
    x,y=np.divmod(predictions["pairs"],len(g))
    keys=predictions["pairs"][todo]
    state=model.inventory(g,sp,keys)
    index,count=vote.between(x[todo],y[todo],g)
    methods=dict(parent=predictions["parent"],minimum=np.minimum.reduce([predictions[k] for k in OPTIONS]))
    for name,values in methods.items():
        margin=(values-vote.rival(x,y,sp,values))[todo]
        s=values[todo]
        for threshold in (.8,.9):
            for kind,mask in vote.proposals(s,margin,index,count,threshold).items():
                kept=np.flatnonzero(mask)
                order=kept[np.lexsort((keys[kept],-s[kept]))]
                for cap in (1,2):
                    t,c=time.monotonic(),time.process_time()
                    after,extra,n=model.selected(g,keys,state,order,cap)
                    cost=dict(wall_s=time.monotonic()-t,cpu_s=time.process_time()-c,
                              qualified=len(order),outside_group=len(order)-len(extra))
                    yield f"{name}_{threshold}_{kind}_{cap}",after,extra,n,cost
            print(name,threshold,flush=True)


def run(d,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"load"):
        before=controls(d)[-1]["phy"]
        source=cache(d,"R135","phy")
        predictions=cache(d,"R207","predictions")
    with timed(clock,"screen"):
        score(d,dest,source,before,proposals(source["groups"],d.sp,predictions))
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),method=digest(vote.__file__),unions=digest(model.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
