"""J006. Read all four out-of-fold predictions separately and score actions."""
import argparse
from collections import defaultdict
import numpy as np

from common import timed
from joint_evidence import base,code,finish,sources,verify
import joint_effects as effects
import joint_gates as gates
from report import table
import witness_cases as data
from witness_features import FIELDS,SETS
import witness_learn as learner
import witness_project as project


def receipts(root,mode):
    files = data.paths(root,data.DEV)
    source = sources(files)
    folds,drivers = {},[]
    for idx in range(len(data.FOLDS)):
        path = root/f"J005-{mode}-{idx}"
        seal = verify(path)
        train,test = data.fold_keys(idx)
        if (seal["source"]!=source or seal["mode"]!=mode or seal["fold"]!=idx or
                tuple(seal["train"])!=train or tuple(seal["test"])!=test or
                seal["params"]!=learner.PARAMS or seal["sets"]!=SETS or tuple(seal["fields"])!=FIELDS):
            raise ValueError("Broken fold receipt")
        drivers.append(seal["driver"])
        files.append(path)
        for key in test:
            if key in folds:
                raise ValueError("Repeated evaluation")
            folds[key] = path
    if any(i!=drivers[0] for i in drivers) or set(folds)!=set(data.DEV):
        raise ValueError("Inconsistent fold evaluation")
    return files,folds


def policy_name(method,c,j):
    return f"{method}_c{round(1000*c):03d}_m{round(1000*j):03d}" if c or j else "R138"


def trial(obs,path):
    d = obs.design
    k = d.key
    tag = dict(key=k,view=d.view,mode=d.mode,taxa=obs.rates["taxa"],
               scale=obs.rates["rate"],clustered=obs.rates["clustered"])
    count = effects.Counter(obs)
    seen = {}
    for method in SETS:
        p = np.load(path/f"{k}-{d.view}-{method}.npy",allow_pickle=False)
        for h in project.project(d,p):
            name = policy_name(method,h.cut,h.join)
            if name=="R138" and method!="direct":
                continue
            if name in seen:
                raise ValueError("Repeated action")
            # Reproduce native calls before any mutation. On every development history,
            # independently re-expand the Seq partition for a nontrivial check as well.
            check = name=="R138" or (h.cut==.8 and h.join==.98)
            scores = count.score(h,check=check)
            if name=="R138":
                if any(scores[k]!=v for k,v in count.base.items()):
                    raise ValueError("No-change gate failed")
            elif "R138" not in seen:
                raise ValueError("Missing no-change control")
            seen[name] = True
            yield dict(policy=name,**tag,method=method if name!="R138" else "none",cut=h.cut,
                 join=h.join,splits=len(h.splits),merges=len(h.edges),**scores)
    if len(seen)!=1+len(SETS)*(len(project.CUT)*len(project.JOIN)-1):
        raise ValueError("Incomplete grid")


def run(dest,mode):
    root = base()
    files,folds = receipts(root,mode)
    dest.mkdir()
    clock,rows,summed,detail,ci = {},defaultdict(list),[],[],[]
    driver = code(__file__,data,effects,gates,project,learner)
    source = sources(files)
    for key in data.DEV:
        with timed(clock,key):
            for obs in data.cases(root,key,mode,full=True):
                for entry in trial(obs,folds[key]):
                    rows[entry["policy"]].append(entry)
    with timed(clock,"evaluate"):
        for name,items in rows.items():
            report,bygroup,bounds = gates.screen(items,data.DEV)
            if name=="R138":
                report.update(decision="control",reasons="none")
            tag = {k:items[0][k] for k in ("policy","mode","method","cut","join")}
            summed.append(dict(**tag,**report))
            detail.extend(dict(policy=name,mode=mode,**r) for r in bygroup)
            ci.extend(dict(policy=name,mode=mode,**r) for r in bounds)
    if driver!=code(__file__,data,effects,gates,project,learner) or sources(files)!=source:
        raise ValueError("Source drift")
    table(dest/"histories.tsv",[r for group in rows.values() for r in group])
    table(dest/"screen.tsv",summed)
    table(dest/"strata.tsv",detail)
    table(dest/"intervals.tsv",ci)
    finish(dest,clock,source,driver,mode=mode,cut=project.CUT,join=project.JOIN,
           recipes=len(summed),screened=[r["policy"] for r in summed if r["decision"]=="check_strata"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("mode",choices=learner.MODES)
    arg = parser.parse_args()
    run(base()/arg.output,arg.mode)
