"""R332. Gate native cross-root paths on every exposed simulation condition."""
from collections import defaultdict
import os
import sys

import numpy as np
import simulate_joins as original
import bridge_path as path
from common import REC, read, digest, timed, write, task_cpus
from lineage_bridge import projection, BASES
from panel import rows
from reference import contains
from report import table
from spaced_report import branch

trial = original.trial
probe = original.probe
TESTS = 75
COUNTS = {"dev":67,"validation":31}


def control():
    src = REC/"results/R187c-dev"
    if digest(src/"cases.tsv")!=read(src/"verified.json")["files"]["cases.tsv"]:
        raise ValueError("Altered prior control")
    return {(r["stage"],r["condition"],int(r["seed"]),r["experiment"]):
            tuple(int(r[k]) for k in ("tp","fp","fn")) for r in rows(src/"cases.tsv")
            if r["experiment"] in BASES and r["mode"]=="phy"}


def infer(pre,arms,sp,lengths,h,root):
    plan, = original.proposals(pre,{"phy":arms["phy"]},sp,lengths,h,root)
    _,g,calls,items,hits = plan
    extra = np.unique(np.concatenate([v for _,_,v in items]))
    z = probe.rescore(original.sequences(root,lengths),sp,extra,task_cpus())
    probe.verify_overlap(len(sp),z,hits)
    for base,info,pairs in items:
        for label,use,addition in path.policies(base,g,sp,calls,h,info,pairs,z):
            if np.any(contains(calls,addition)):
                raise ValueError("Old pair in additions")
            if label.endswith(":original"):
                new,seen,n = projection(g,info,use)
                target = trial.extra_pairs(len(g),g,new,sp,np.flatnonzero(seen))
                if not np.array_equal(addition,np.sort(target)) or len(target)!=n:
                    raise ValueError("Control membership")
            yield base,label,addition,int(use.sum()),calls


def case(stage,folder,row,expected):
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,folder)
    if "phy" not in arms:
        return
    root = folder/f"{row['condition']}_{row['seed']}"/"seq"
    previous = None
    for base,label,extra,n,calls in infer(pre,arms,sp,lengths,h,root):
        if previous is None:
            previous = trial.summary(calls,truth)
        after = trial.summary(np.sort(np.r_[calls,extra]),truth)
        if label.endswith(":original"):
            desired = expected.pop((stage,row["condition"],int(row["seed"]),base))
            if desired!=tuple(after[k] for k in ("tp","fp","fn")):
                raise ValueError("R187c not reproduced")
        yield dict(stage=stage,condition=row["condition"],seed=row["seed"],mode="phy",
               experiment=label,joins=n,additions=len(extra),**after,
               **{"d_"+k:v-previous[k] for k,v in after.items()})


def summary(data):
    parts = defaultdict(list)
    for r in data:
        parts[r["experiment"],r["stage"],r["condition"]].append(r)
    if len(parts)!=TESTS*14:
        raise ValueError("Missing arms or conditions")
    partial = []
    combined = []
    for label in sorted({a for a,s,c in parts}):
        minima = []
        for stage,n in COUNTS.items():
            selected = []
            for (a,s,c),items in sorted(parts.items()):
                if (a,s)!=(label,stage):
                    continue
                if len({r["seed"] for r in items})!=len(items):
                    raise ValueError("Duplicate seeds")
                info = branch(items)
                minima.extend(info["d_"+k] for k in ("precision","recall","f1"))
                partial.append(dict(experiment=label,stage=s,condition=c,**info))
                selected.extend(items)
            if len(selected)!=n:
                raise ValueError("Incomplete exposed data")
            combined.append(dict(experiment=label,stage=stage,**branch(selected)))
        if len(minima)!=42:
            raise ValueError("Incomplete conditions")
        advance = (min(minima)>=0 and not label.endswith(":original")
                   and all(v["tp_added"]>0 for v in combined[-2:]))
        for v in combined[-2:]:
            v.update(min_dp=min(minima[::3]),min_dr=min(minima[1::3]),
                     min_df=min(minima[2::3]),advance=advance)
    return partial,combined


def run(dest):
    probe.validate()
    dest.mkdir()
    clock = {}
    expected = control()
    data = []
    for stage,folder,row in trial.sim_cases():
        if stage not in COUNTS:
            raise ValueError("Unknown simulation set")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            data.extend(case(stage,folder,row,expected))
    if expected or len(data)!=sum(COUNTS.values())*TESTS:
        raise ValueError("Missing controls")
    partial,combined = summary(data)
    for name,values in (("cases",data),("strata",partial),("summary",combined)):
        table(dest/(name+".tsv"),values)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="dev",clock=clock,
        code=digest(__file__),path=digest(path.__file__),scoring=digest(probe.__file__),
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
