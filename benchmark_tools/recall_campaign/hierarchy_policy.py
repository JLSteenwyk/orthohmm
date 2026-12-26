"""R402. Can hierarchical HMM agreement add explicit orthologs without disrupting earlier calls?"""
import os
import sys
import time

import numpy as np
import hierarchy as model
import teacher_merge as merge
from types import SimpleNamespace
from common import HERE, REC, digest, timed, write
from partial_review import source
from panel import rows
from reference import Dataset, contains
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score


def single_domain(source, to, subset):
    n = len(source)
    low = np.full(n,n,np.int64)
    high = np.full(n,-1,np.int64)
    np.minimum.at(low,source[subset],to[subset])
    np.maximum.at(high,source[subset],to[subset])
    return low==high


def views(g,lineage,left,right,selected):
    a,b = g[left],g[right]
    contained = single_domain(g,lineage,selected)
    entire = single_domain(g,lineage,np.ones(len(g),bool))
    yield "all",np.ones(len(a),bool)
    yield "contained",contained[a]&contained[b]
    yield "intact",entire[a]&entire[b]


def tests(g,z,assigned):
    l,r = np.divmod(z["keys"],len(g))
    take = g[l]!=g[r]
    guards = list(views(g,z["lineage"],l,r,assigned))
    for gap,sure in (("open",take),("local",take&(z["gap"]>=.1)),("floor",take&(z["floor"]>=.1))):
        for rule,member in (("any",take),("observed",z["direct"]),("two",z["both"]),
                            ("tree",z["tree"]),("either",z["tree"]|z["rbh"])):
            for guard,eligible in guards:
                yield f"{gap}:{rule}:{guard}",sure&member&eligible


def variants(g,sp,native,source_,name):
    for mode in model.MODES:
        d = SimpleNamespace(name=name)
        z = cache(d,"R401",mode)
        k = z["keys"]
        x,y = np.divmod(k,len(g))
        distinct = g[x]!=g[y]
        if contains(native,k[distinct]).any():
            raise ValueError("Prior calls cross controlled sources")
        state = merge.inventory(g,sp,k[distinct])
        priority = np.lexsort((k,-z["affinity"],-z["gap"],-z["floor"]))
        rank = np.empty(len(k),int)
        rank[priority] = np.arange(len(k))
        preference = np.argsort(rank[distinct])
        for policy,mask in tests(g,z,source_):
            t,cpu = time.monotonic(),time.process_time()
            ids = preference[mask[distinct][preference]]
            after,extra,n = merge.selected(g,k[distinct],state,ids,1)
            cost = dict(wall_s=time.monotonic()-t,cpu_s=time.process_time()-cpu,
                       proposed=len(ids),overlap_blocked=len(ids)-len(extra))
            yield mode+":"+policy,after,extra,n,cost


def run(name,dest):
    model.prior.validate()
    clock = {}
    dest.mkdir()
    with timed(clock,"inputs"):
        record, = (r for r in rows(HERE/"R401_jobs.tsv") if r["dataset"]==name)
        proof = source(REC/f"results/R401-{name}",record["sha256"])
        if proof["code"]!=digest(model.__file__):
            raise ValueError("Unbound recursion")
        with np.load(REC/f"results/R400-{name}/graph.npz") as graph:
            assigned = graph["membership"]>=0
        if digest(REC/f"results/R400-{name}/verified.json") != proof["input"]:
            raise ValueError("Inconsistent family membership")
        source(REC/f"results/R400-{name}",proof["input"])
        panel = Dataset(name)
        base = cache(panel,"R135","phy")
        old = controls(panel)[-1]["phy"]
    with timed(clock,"screen"):
        runs = variants(base["groups"],panel.sp,base["keys"],assigned,name)
        score(panel,dest,base,old,runs)
        results = list(rows(dest/"scores.tsv"))
        if len({r["experiment"] for r in results})!=90:
            raise ValueError("Incomplete factorial")
    write(dest/"verified.json",dict(dataset=name, job=os.environ["SLURM_JOB_ID"],clock=clock,
        input=record["sha256"],code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
