"""R445. Replay the fixed direct rule and inventory costs, not an end-to-end estimate."""
from collections import defaultdict
import os
import sys

import numpy as np
import contrast_transfer as trial
import contrast_effect as study
from common import HERE,REC,digest,write,timed
from panel import rows
from partial_review import source
from report import table
from screen_combine import cache
from teacher_data import Input


def summarize(name):
    path = REC/f"results/R439-{name}"
    job, = (r for r in rows(HERE/"R439_jobs.tsv") if r["dataset"]==name)
    stored = source(path,job["sha256"])
    data = defaultdict(list)
    for r in rows(path/"alignment.tsv"):
        data[r["kind"]].append(r)
    for kind,subset in data.items():
        clock = stored["clock"][kind]
        yield dict(kind=kind,alignments=len(subset),wall_s=clock["wall_s"],cpu_s=clock["cpu_s"],
             source_table_sha256=stored["files"]["alignment.tsv"],
             **{k:sum(int(x[k]) for x in subset) for k in ("genes","columns","pairs","opponents","comparisons")})


def one(kind,z,eligible,kept):
    v = z["site"]
    if len(kept) and not study.contains(z["keys"][eligible],kept).all():
        raise ValueError("Ineligible extra pairs")
    supported = eligible&trial.site_mask(v)
    selected = study.contains(kept,z["keys"])
    if np.any(selected&~supported) or np.sum(selected)!=len(kept):
        raise ValueError("Candidates differ")
    for step,subset in (("initial",np.ones(len(v),bool)),("shortlist",eligible),
                   ("sites",supported),("after_cap",selected)):
        count,measured,_,_,direct,young = v[subset].T
        yield dict(kind=kind,stage=step,pairs=len(count),opponents=int(count.astype(np.int64).sum()),
                   measured=int(measured.astype(np.int64).sum()),absent=int((count==0).sum()),
                   incomplete=int((measured<count).sum()),direct=int(((direct>1.)&(measured==count)).sum()),
                   young_only=int(((direct<=1.)&(young>1.)&(measured==count)).sum()))


def reproduce(d,control,expected):
    ext = study.external(d,control)
    g = control["groups"]
    selected = trial.short_external(ext)
    groups,keys,merges = trial.project(ext,g,d.sp,selected&trial.site_mask(ext["site"]))
    if (not np.array_equal(groups,expected["groups"]) or not np.array_equal(keys,expected["external"])
            or len(np.unique(g))-len(np.unique(groups))!=merges):
        raise ValueError("Fragmented projection changed")
    yield from one("external",ext,selected,keys)
    if d.name=="qfo":
        internal = study.internal(d,control)
        selected = trial.short_internal(internal)
        keys = internal["keys"][selected&trial.site_mask(internal["site"])]
        if not np.array_equal(keys,expected["internal"]):
            raise ValueError("Retained projection changed")
        yield from one("internal",internal,selected,keys)


def run(name,dest):
    stamp = trial.lock()
    dest.mkdir()
    clock = {}
    with timed(clock,"reproduce"):
        d = Input(name)
        baseline,chosen = cache(d,"R135","phy"),cache(d,"R442","candidate")
        table(dest/"projection.tsv",list(reproduce(d,baseline,chosen)))
        table(dest/"costs.tsv",list(summarize(name)))
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,lock=stamp,dataset=name,
               code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
