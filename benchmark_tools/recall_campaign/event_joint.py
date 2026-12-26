"""R428. Combine rate-calibrated strict support with weak-edge alternatives."""
import os
import sys
import time

import numpy as np
import event_augmented as model
from event_score import rank,merge,score,controls
from common import HERE,REC,digest,timed,write
from panel import rows
from partial_review import source
from reference import Dataset,contains
from screen_combine import cache
from stress_cli import validate

COMPONENTS = {"A":("R426","narrow:strict:rbh:4"),"D":("R407","weak90_d1:strict:novel:4")}


def decisions(z):
    local = z["local"]
    measured = z["valid"] & (z["votes"]>=3)
    narrow = measured & (local>=1./1.5) & (local<=1.5)
    band = measured & (local>=.5) & (local<=2.)
    both = band & (z["global_rate"]>=.5) & (z["global_rate"]<=2.)
    keep = z["old"] & z["rbh"] & z["strict"] & narrow
    order = rank(z)
    a = order[keep[order]]
    d = np.lexsort((z["keys"],~z["direct"],~z["rbh"]))
    d = d[~z["old"][d]]
    yield "A",a
    yield "D",d
    yield "unfiltered",np.r_[a,d]
    for label,gate in (("narrow",narrow),("band",band),("joint",both),
                       ("direct",band&z["direct"]),("mutual",band&z["rbh"]),("inside",band&z["inside"])):
        yield label,np.r_[a,d[gate[d]]]


def prepare(g,sp,prior,z):
    pairs = z["keys"]
    x,y = np.divmod(pairs,len(g))
    fresh = g[x]!=g[y]
    if contains(prior,pairs[fresh]).any() or np.any(sp[x]==sp[y]) or np.any(np.diff(pairs)<=0):
        raise ValueError("Unverified preexisting calls")
    z = {k:v[fresh] for k,v in z.items()}
    return z,merge.inventory(g,sp,z["keys"])


def variants(g,sp,prior,z):
    expr,state = prepare(g,sp,prior,z)
    for label,ordered in decisions(expr):
        start,cpu = time.monotonic(),time.process_time()
        new,extra,n = merge.selected(g,expr["keys"],state,ordered,4)
        stats = dict(wall_s=time.monotonic()-start,cpu_s=time.process_time()-cpu,
                  candidates=len(ordered),retained_a=int(contains(extra,expr["keys"][ordered[expr["old"][ordered]]]).sum()))
        yield label,new,extra,n,stats


def control(name,dest):
    result = {(r["experiment"],r["endpoint"]):r for r in rows(dest/"scores.tsv")}
    for tag,(source_id,arm) in COMPONENTS.items():
        reference = [r for r in rows(HERE/f"{source_id}_scores.tsv")
                     if r["dataset"]==name and r["experiment"]==arm]
        if len(reference)!=(3 if name=="qfo" else 1):
            raise ValueError("Control roster")
        for r in reference:
            measured = result[tag,r["endpoint"]]
            for k in ("tp","fp","fn","precision","recall","f1","joins","groups","singletons",
                      "cross_pairs","all_pairs","native","extra_pairs"):
                if r[k]!=measured[k]:
                    raise ValueError((name,r["endpoint"],tag,k,measured[k],r[k]))
    for (label,k),v in result.items():
        if label!="D" and v["retained_a"]!=result["A",k]["extra_pairs"]:
            raise ValueError("Lost a trusted addition")


def run(name,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        job, = (r for r in rows(HERE/"R427_jobs.tsv") if r["dataset"]==name)
        stamp = source(REC/f"results/R427-{name}",job["sha256"])
        if stamp["code"]!=digest(model.__file__):
            raise ValueError("New feature code")
        d = Dataset(name)
        z = cache(d,"R427","evidence")
        initial = cache(d,"R135","phy")
        canonical = controls(d)[-1]["phy"]
    with timed(clock,"combined"):
        score(d,dest,initial,canonical,variants(initial["groups"],d.sp,initial["keys"],z))
        control(name,dest)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),source=job["sha256"],files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
