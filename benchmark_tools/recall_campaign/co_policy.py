"""R405. Screen cross-clade co-orthology candidates against R135 and prior controls."""
import os
import sys
import time

import numpy as np

import co_lineage as co
import teacher_merge as merge
from common import HERE,REC,digest,timed,write
from panel import rows
from partial_review import source
from reference import Dataset,contains
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score


def masks(z):
    eligible = z["gap"]>0
    for guard,passing in (("all",eligible),("local",z["gap"]>=.10),("floor",z["floor"]>=.10)):
        for label,requirement in (("any",eligible),("direct",z["direct"]),
                                  ("tree",z["tree"]),("either",z["tree"]|z["rbh"])):
            yield guard+":"+label,passing&requirement


def choices(g,sp,native,z):
    k = z["keys"]
    x,y = np.divmod(k,len(g))
    distinct = g[x]!=g[y]
    k = k[distinct]
    if contains(native,k).any():
        raise ValueError("Prior call across original groups")
    state = merge.inventory(g,sp,k)
    weight = [z[key][distinct] for key in ("affinity","gap","floor")]
    priority = np.lexsort((k,*[-x for x in weight]))
    for policy,mask in masks(z):
        ids = priority[mask[distinct][priority]]
        for cap in (1,2,4):
            t,cpu = time.monotonic(),time.process_time()
            after,extra,n = merge.selected(g,k,state,ids,cap)
            cost = dict(wall_s=time.monotonic()-t,cpu_s=time.process_time()-cpu,
                       proposed=len(ids),overlap_blocked=len(ids)-len(extra))
            yield f"{policy}:{cap}",after,extra,n,cost


def variants(d,base):
    for mode in co.METHODS:
        z = cache(d,"R404",mode)
        for policy,*outputs in choices(base["groups"],d.sp,base["keys"],z):
            yield (mode+":"+policy,*outputs)


def run(name,dest):
    co.model.prior.validate()
    clock = {}
    dest.mkdir()
    with timed(clock,"inputs"):
        record, = (r for r in rows(HERE/"R404_jobs.tsv") if r["dataset"]==name)
        proof = source(REC/f"results/R404-{name}",record["sha256"])
        if proof["code"]!=digest(co.__file__) or proof["model"]!=digest(co.model.__file__):
            raise ValueError("Recursion has changed")
        source(REC/f"results/R400-{name}",proof["input"])
        d = Dataset(name)
        base = cache(d,"R135","phy")
        old = controls(d)[-1]["phy"]
    with timed(clock,"screen"):
        score(d,dest,base,old,variants(d,base))
        results = list(rows(dest/"scores.tsv"))
        if len({r["experiment"] for r in results})!=144:
            raise ValueError("Incomplete factorial")
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        input=record["sha256"],code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
