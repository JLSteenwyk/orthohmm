"""R412. Whole-panel paired influence audit of the locked R408 nomination, not a tuning step."""
import os
import sys

import numpy as np

import complement_replay as selection
from common import HERE,REC,digest,timed,write
from panel import rows
from partial_review import source
from reference import Dataset
from report import table
from scores import Outcome,paired
from screen_combine import cache
from sensitivity import METRICS,dependency,scores,withhold


def estimates(ref,old,new):
    quantile = paired(ref,old,new)
    if quantile is None:
        return []
    return [dict(endpoint=ref.name,metric=k,delta=new.score[i]-old.score[i],
                 low=quantile[0][i],high=quantile[1][i],
                 changed_units=int(np.any(old.counts!=new.counts,axis=1).sum()),
                 units=len(old.counts))
            for i,k in enumerate(METRICS)]


def run(name,dest):
    dest.mkdir()
    clock,intervals,drop,connected = {},[],[],[]
    with timed(clock,"inputs"):
        entry, = (q for q in rows(HERE/"R409_jobs.tsv") if q["dataset"]==name)
        path = REC/f"results/R409-{name}"
        proof = source(path,entry["sha256"])
        if proof["lock"]!=selection.lock():
            raise ValueError("Selection mismatch")
        d = Dataset(name)
        base = cache(d,"R135","phy")
        with np.load(path/"projection.npz") as z:
            if not np.array_equal(z["original"],base["groups"]) or not np.array_equal(z["native"],base["keys"]):
                raise ValueError("Different baseline")
            after,extra = z["final"],z["extra"]
        union = np.union1d(base["keys"],extra)
        if len(union)!=len(base["keys"])+len(extra):
            raise ValueError("Original overlap")
    with timed(clock,"influence"):
        for r in d.refs:
            old = Outcome(r,pairs=base["keys"]) if r.qfo else Outcome(r,groups=base["groups"])
            new = Outcome(r,pairs=union) if r.qfo else Outcome(r,groups=after)
            expected, = (q for q in rows(HERE/"R408_scores.tsv") if q["endpoint"]==r.name
                          and q["experiment"]==selection.RULE)
            if any(new.summary[k]!=float(expected[k]) for k in (*METRICS,"tp","fp","fn")):
                raise ValueError("Whole-set score mismatch")
            intervals.extend(estimates(r,old,new))
            if r.name=="VGNC":
                connected.extend(dependency(r,"phy",old,new))
            for sp in np.unique(d.sp):
                if r.name!="OrthoBench" and not np.any((d.sp[r.x]==sp)|(d.sp[r.y]==sp)):
                    continue
                drop.append(dict(endpoint=r.name,index=sp,**scores(withhold(r,old,sp),withhold(r,new,sp))))
    table(dest/"omissions.tsv",drop)
    table(dest/"intervals.tsv",intervals)
    if connected:
        table(dest/"connected.tsv",connected)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        code=digest(__file__),input=entry["sha256"],files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
