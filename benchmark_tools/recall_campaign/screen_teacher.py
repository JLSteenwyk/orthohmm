"""R208: test the transfer of internally inferred labels to previously isolated copies."""
import os
import sys
import time
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from common import REC,digest,timed,write
from reference import Dataset
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score
from stress_cli import validate
from teacher_fit import LEVELS,OPTIONS
import teacher_merge as model


def proposals(g,sp,predictions):
    todo=~predictions["prior"]
    keys=predictions["pairs"][todo]
    state=model.inventory(g,sp,keys)
    values={k:predictions[k][todo] for k in OPTIONS}
    values["minimum"]=np.minimum.reduce(list(values.values()))
    for choice,v in values.items():
        ordered=np.lexsort((keys,-v))
        for threshold in LEVELS:
            order=ordered[v[ordered]>=threshold]
            for limit in (1,2,4):
                t,c=time.monotonic(),time.process_time()
                after,extra,n=model.selected(g,keys,state,order,limit)
                cost=dict(wall_s=time.monotonic()-t,cpu_s=time.process_time()-c,
                          qualified=len(order),outside_group=len(order)-len(extra))
                yield f"{choice}_{threshold}_{limit}",after,extra,n,cost
        print(choice,flush=True)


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
          source=digest(__file__),method=digest(model.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
