"""R438. Family bootstrap and taxon/connected-unit deletion for the fixed AB change."""
import os
import sys

import numpy as np

import disjoint_events as method
from common import HERE,REC,digest,timed,write
from complement_effect import estimates
from panel import rows
from partial_review import source
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache
from sensitivity import METRICS,dependency,scores,withhold


def influence(d,base,new,union,expected,dest):
    intervals,drop,connected = [],[],[]
    for r in d.refs:
        old = Outcome(r,pairs=base["keys"]) if r.qfo else Outcome(r,groups=base["groups"])
        now = Outcome(r,pairs=union) if r.qfo else Outcome(r,groups=new)
        obs = expected[r.name]
        if (any(now.summary[k]!=float(obs[k]) for k in (*METRICS,"tp","fp","fn"))
                or any(abs(now.score[j]-old.score[j]-float(obs["vs_selected_delta_"+k]))>1e-14
                       for j,k in enumerate(METRICS))):
            raise ValueError("Mismatched whole score")
        intervals.extend(estimates(r,old,now))
        if r.name=="VGNC":
            connected.extend(dependency(r,"phy",old,now))
        for sp in np.unique(d.sp):
            if r.name!="OrthoBench" and not np.any((d.sp[r.x]==sp)|(d.sp[r.y]==sp)):
                continue
            drop.append(dict(endpoint=r.name,index=sp,**scores(withhold(r,old,sp),withhold(r,now,sp))))
    table(dest/"omissions.tsv",drop)
    table(dest/"intervals.tsv",intervals)
    if connected:
        table(dest/"connected.tsv",connected)


def run(name,dest):
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        job, = (r for r in rows(HERE/"R433_jobs.tsv") if r["dataset"]==name)
        root = REC/f"results/R433-{name}"
        binding = source(root,job["sha256"])
        if binding["code"]!=digest(method.__file__):
            raise ValueError("Different decisions")
        d = Dataset(name)
        base = cache(d,"R135","phy")
        expected = {r["endpoint"]:r for r in rows(root/"scores.tsv")}
        with np.load(root/"candidate.npz") as z:
            new = z["groups"]
            extra = method.check(base["groups"],new,d.sp,base["keys"],z["external"],z["internal"])
    with timed(clock,"influence"):
        influence(d,base,new,np.sort(np.r_[base["keys"],extra]),expected,dest)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
             code=digest(__file__),input=job["sha256"],files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
