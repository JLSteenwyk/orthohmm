"""R245. Are high-precision profile and intact-clade recoveries complementary?"""
import argparse
from itertools import combinations
import os
import time

import numpy as np

from flow_compatibility import merge
from flow_score import rec
from profile_link import predictions
import profile_reconcile as phy
from screen_flow_witness import projections as witnesses
from panel import rows
from common import HERE,REC,write,digest,timed
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score
from reference import Dataset
from stress_cli import validate


def safest(data,scope):
    eligible = []
    for row in data:
        label = row["experiment"]
        if scope and (not label.startswith(scope+"_") or "_repartition_" in label):
            continue
        if row["point_gate"]=="True" and float(row["d_mean"])>0:
            eligible.append((-float(row["mean_F1"]),label))
    return min(eligible)[1] if eligible else None


def selection(paired_only=False):
    plan = {"W":("R236","global_ok_H_paired")}
    for tag,run,scope in (("O","R243","overlap"),("D","R243","disjoint"),("P","R231","")):
        if paired_only and run=="R243":
            continue
        arm = safest(rows(HERE/(run+"_screen.tsv")),scope)
        if arm:
            plan[tag] = (run,arm)
    return plan


def retrieve(d,source,plan):
    g = source["groups"]
    z = cache(d,"R224","evidence")
    e = cache(d,"R235","witness")
    result = {"W":next(x[2] for x in witnesses(g,z,e) if x[0]==plan["W"][1])}
    meta = cache(d,"R230","features")
    if "P" in plan:
        result["P"] = next(x[2] for x in predictions(g,meta) if x[0]==plan["P"][1])
    if "O" in plan or "D" in plan:
        prior = cache(d,"R201","prior")
        leaders = rec.Leaders(*(prior[k] for k in ("offset","target","score","runner")))
        agree = phy.repeated(meta)
        for tag in ("O","D"):
            if tag in plan:
                label = plan[tag][1]
                arm, = [k for k in phy.ARMS if label.startswith(k+"_")]
                a = cache(d,"R242",arm)
                info = phy.details(g,source["keys"],a,meta,agree,leaders,d.sp)
                result[tag] = next(calls for kind,active,calls in phy.profiles(info)
                                   if label==arm+"_"+kind)
    return result


def reserve(g,options):
    """Complete connected components or none. No indirect cross-pairs."""
    occupied = np.zeros(len(g),bool)
    out = []
    skipped = 0
    for calls in options:
        blocks,kept,_ = merge(g,calls)
        if not kept.all():
            raise ValueError("Unexpected oversized input")
        a,b = np.divmod(calls,len(g))
        blocked = np.zeros(len(g),bool)
        blocked[blocks[occupied[g]]] = True
        take = ~blocked[blocks[a]]
        occupied[g[a[take]]] = True
        occupied[g[b[take]]] = True
        skipped += int((~take).sum())
        out.append(calls[take])
    keys = np.sort(np.concatenate(out+[np.empty(0,np.int64)]))
    new,kept,count = merge(g,keys)
    if not kept.all() or np.any(np.diff(keys)<=0):
        raise ValueError("Unexpected component or duplicate")
    return new,keys,count,skipped


def projections(g,plan,options):
    for n in range(len(plan)+1):
        for codes in combinations(plan,n):
            t = time.monotonic(),time.process_time()
            new,extra,joins,rejected = reserve(g,[options[k] for k in codes])
            yield "".join(codes) or "none",new,extra,joins,dict(
                wall_s=time.monotonic()-t[0],cpu_s=time.process_time()-t[1],conflict_pairs=rejected)


def verify(d,dest,plan):
    expected = {}
    for sym,(run,trial) in plan.items():
        expected[sym] = {r["endpoint"]:r for r in rows(HERE/(run+"_scores.tsv"))
                         if r["experiment"]==trial}
    count = 0
    for row in rows(dest/"scores.tsv"):
        if row["experiment"] not in expected:
            continue
        base = expected[row["experiment"]][row["endpoint"]]
        for name in ("tp","fp","fn","precision","recall","f1","groups","singletons","native","cross_pairs"):
            if float(row[name])!=float(base[name]):
                raise ValueError(("Component mismatch",name,row["experiment"],row[name],base[name]))
        count += 1
    if count != len(plan)*len(d.refs):
        raise ValueError("Incomplete component audit")


def run(d,dest,paired_only):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        plan = selection(paired_only)
        source = cache(d,"R135","phy")
        control = controls(d)[-1]["phy"]
        options = retrieve(d,source,plan)
    with timed(clock,"score"):
        score(d,dest,source,control,projections(source["groups"],plan,options))
        verify(d,dest,plan)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],
         plan=plan,clock=clock,code=digest(__file__),sources={r:digest(HERE/(r+"_screen.tsv"))
         for r in (("R236","R231") if paired_only else ("R236","R231","R243"))},
         files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--paired-only",action="store_true")
    args = p.parse_args()
    run(Dataset(args.dataset),REC/"results"/args.run,args.paired_only)
