"""R407: evaluate conditional support under alternative equally parsimonious events."""
import os
import sys
import time

import numpy as np
import local_reconcile as design
import teacher_merge as merge
from common import HERE,REC,digest,timed,write
from panel import rows
from partial_review import source
from reference import Dataset,contains
from report import table
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition
from screen_islands import controls
from screen_outgroup import score


def strata(z):
    available,old = z["flags"],z["old"]
    for feature,label in ((available>0,"possible"),(available>=3,"unanimous"),(available==7,"strict")):
        for domain,retain in (("new",~old),("shared",old),("every",np.ones(len(old),bool))):
            yield label,domain,feature&retain


def candidates(z):
    for code,consensus in (("unanimous",z["flags"]>=3),("strict",z["flags"]==7)):
        for label,gate in (("all",z["flags"]>0),("direct",z["direct"]),("anchor",z["rbh"]),
                           ("kept",z["old"]),("novel",~z["old"])):
            yield code+":"+label,consensus&gate


def choices(g,sp,prior,z):
    keys = z["keys"]
    x,y = np.divmod(keys,len(g))
    elig = g[x]!=g[y]
    k = keys[elig]
    if contains(prior,k).any():
        raise ValueError("Original cross-component prediction")
    state = merge.inventory(g,sp,k)
    priority = np.lexsort((k,~z["direct"][elig],~z["old"][elig],~z["rbh"][elig],
                           z["flags"][elig]<7))
    for label,select in candidates(z):
        edge = priority[select[elig][priority]]
        for cap in (1,2,4):
            wall,cpu = time.monotonic(),time.process_time()
            after,extra,n = merge.selected(g,k,state,edge,cap)
            cost = dict(wall_s=time.monotonic()-wall,cpu_s=time.process_time()-cpu,
                        proposed=len(edge),overlap_blocked=len(edge)-len(extra))
            yield f"{label}:{cap}",after,extra,n,cost


def variants(panel,base,stats):
    prior = {r.name:Outcome(r,pairs=base["keys"]) for r in panel.refs if r.qfo}
    for name in design.VARIANTS:
        z = cache(panel,"R406",name)
        k = z["keys"]
        distinct = ~contains(base["keys"],k)
        for stage,domain,select in strata(z):
            keys = k[select & distinct]
            for r in panel.refs:
                if not r.qfo:
                    continue
                before = prior[r.name]
                result = addition(r,before,keys)
                stats.append(dict(variant=name,consensus=stage,source=domain,endpoint=r.name,
                                  extra=len(keys),**result.summary,**result.change(before)))
        for policy,*rest in choices(base["groups"],panel.sp,base["keys"],z):
            yield (name+":"+policy,*rest)


def run(name,dest):
    design.model.prior.validate()
    clock,stats = {},[]
    dest.mkdir()
    with timed(clock,"load"):
        job, = (q for q in rows(HERE/"R406_jobs.tsv") if q["dataset"]==name)
        proof = source(REC/f"results/R406-{name}",job["sha256"])
        if proof["code"]!=digest(design.__file__) or proof["dp"]!=digest(design.solve.__file__):
            raise ValueError("Unbound resolution")
        source(REC/f"results/R400-{name}",proof["input"])
        d = Dataset(name)
        base = cache(d,"R135","phy")
        old = controls(d)[-1]["phy"]
    with timed(clock,"score"):
        score(d,dest,base,old,variants(d,base,stats))
        if stats:
            table(dest/"strata.tsv",stats)
        if len({r["experiment"] for r in rows(dest/"scores.tsv")})!=120:
            raise ValueError("Missing candidate")
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        code=digest(__file__),states=job["sha256"],files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
