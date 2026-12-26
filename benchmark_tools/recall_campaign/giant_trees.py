"""R557: budgeted, independent HMM tree proposals from split giant contexts only."""
import os
import sys

import numpy as np

from common import HERE, REC, digest, read, task_cpus, timed, write
import giant_capacity as capacity
from panel import ENDPOINTS, rows

ct = capacity.gf.ct
ARM = "relative200"


def permitted(data):
    selected = [r for r in data if r["arm"]==ARM and r["raw_support"]=="False"]
    if (len(selected)!=len(ENDPOINTS) or set(r["endpoint"] for r in selected)!=set(ENDPOINTS)
            or any(not (0<=float(r["max_gain"])<=1) for r in selected)):
        raise ValueError("Incomplete global opportunity")
    return sum(float(r["max_gain"]) for r in selected)/len(ENDPOINTS) >= .002


def roster(d):
    if not permitted(rows(HERE/"R556_bounds.tsv")):
        raise ValueError("Do not advance")
    src = REC/f"results/R556-{d.name}"
    record = read(src/"verified.json")
    data,census,previous = capacity.source(d)
    if (record["dataset"]!=d.name or record["source"]!=previous
            or record["code"]!=digest(capacity.__file__)
            or record["files"]["bounds.tsv"]!=digest(src/"bounds.tsv")):
        raise ValueError("Different opportunity assessment")
    row, = (r for r in census if r["arm"]==ARM)
    ctx = capacity.segment(d,data,row)
    if np.any(ctx["regime"]>1):
        raise ValueError("Incorrect cap")
    return ctx,data[1],digest(src/"verified.json")


def settings_for(d,stamp):
    tree,config,seq,species,settings = ct.setup(d,stamp)
    settings.update(arm=ARM,driver=digest(__file__),capacity=digest(capacity.__file__))
    return tree,config,seq,species,settings


def schedule(ctx,part):
    indices,queries = ct.roster(ctx,part)
    if len(queries) != len(indices) or any(len(g)>200 or len(g)<3
                                          or modes!=["global"] for g,modes in queries):
        raise ValueError("Unexpected family roster")
    return list(map(int,indices)),queries


def run(ds,dest,part):
    ct.ft.validate()
    dest.mkdir()
    threads = task_cpus()
    clock = {}
    with timed(clock,"inputs"):
        d = ct.scope.ContextInput(ds)
        ctx,_,stamp = roster(d)
        index,records = schedule(ctx,part)
        if not index:
            raise ValueError("No families scheduled")
        tree,config,sequences,species,settings = settings_for(d,stamp)
        write(dest/"inputs.json",dict(settings=settings,indices=index))
        print("contexts",len(index),"genes",int(ctx["size"][index].sum()),flush=True)
    with timed(clock,"trees"):
        n,trees = ct.ft.infer(d,records,dest,config,tree,sequences,species,threads,modes=("global",))
    with timed(clock,"check"):
        if trees!=n or n!=len(index):
            raise ValueError("Not all families reconciled")
        ct.summarize(dest,ctx,index,part=="pilot")
    ct.ft.validate()
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=ds,
          part=part,threads=threads,clock=clock,settings=settings,trees=trees,
          files={f.name:digest(f) for f in dest.iterdir() if f.is_file()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
