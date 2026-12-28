"""J003. Verify both frozen arms, count errors and assess the occupancy proxy."""
import argparse
from collections import defaultdict
import os
from pathlib import Path
from statistics import mean

import numpy as np

import joint_runs as jr
from common import WORKING, digest, read, timed, write
from joint_scores import (case_truth, changes, connected, hits, labels, measures,
                          paths, production_evidence, subset, tab)
from joint_occupancy import occupancy, propensity
from report import table


def input_audit(src):
    seal = read(src/"verified.json")
    if (any(digest(src/k)!=v for k,v in seal["files"].items()) or
            digest(src/"panel/history.json")!=seal["history"]):
        raise ValueError("Different trial evidence")
    history = read(src/"panel/history.json")
    key = history["spec"]["key"]
    if seal["spec"]!=history["spec"] or history["spec"]!=jr.panel.design(key):
        raise ValueError("Panel identity changed")
    items = read(src/"inputs.json")
    if tuple(item["condition"] for item in items)!=jr.panel.VIEWS:
        raise ValueError("Incomplete views")
    all_genes = {g for loc in history["loci"] for g in loc["tips"]}
    lost,omitted = set(history["losses"]), set(history["omissions"])
    excluded = (set(), lost, omitted, lost|omitted)
    common = all_genes - lost - omitted
    for i,item in enumerate(items):
        _,truth,files,owners,_ = jr.case_inputs(item)
        if owners.keys()!=all_genes-excluded[i] or truth["history"]!=seal["history"]:
            raise ValueError("Observation masks differ from history")
        case = case_truth(history,item["truth"],owners)
        yield key,item,files,case,common,history


def read_arms(src,view,case,files):
    rows = list(tab(src/f"{view}.tsv"))
    result = {}
    source = {Path(v["path"]).name:v["sha256"] for v in files}
    for row in rows:
        mode,arm = row["mode"],row["arm"]
        folder = src/f"{view}-{mode}-{arm}"
        if (row["view"]!=view or (mode,arm) in result or row["receipt"]!=digest(folder/"status.json")
                or row["command"]!=digest(folder/"command.json") or row["log"]!=digest(folder/"native.log")
                or source!={p.name:digest(p) for p in (folder/"input").iterdir()}):
            raise ValueError("Wrong arm receipt")
        record = production_evidence(folder,mode,arm,case.owners)
        if record is not None:
            metrics = measures(record[1],case.truth,case.owners)
            if (any(metrics[k]!=float(row[k]) for k in ("tp","fp","fn","precision","recall","f1","coverage"))
                    or row["audit"]!=digest(folder/"audit.json")):
                raise ValueError("Recomputed score differs")
        result[mode,arm] = record
    if set(result)!=set(jr.ARMS):
        raise ValueError("Missing attempted treatment")
    return result


def loss_signal(groups, owners, rates):
    anchors = occupancy(groups,owners)
    data = []
    for sp,row in anchors.items():
        n,p,d = propensity(row)
        if d is None:
            raise ValueError("No occupancy denominators")
        data.append(dict(species=sp,anchors=n,present=p,estimate=d,propensity=rates[sp]))
    x = [r["estimate"] for r in data]
    y = [r["propensity"] for r in data]
    correlation = float(np.corrcoef(x,y)[0,1]) if len(set(x))>1 and len(set(y))>1 else None
    return data,dict(min_anchors=min(r["anchors"] for r in data),
                 mae=mean(abs(i-j) for i,j in zip(x,y)),bias=mean(x)-mean(y),
                 correlation=correlation,sd_estimate=float(np.std(x)))


def assess(src,results):
    observations = {}
    for key,item,files,case,common,history in input_audit(src):
        view = item["condition"]
        tag = dict(key=key,view=view,seed=history["spec"]["seed"],taxa=history["spec"]["taxa"],
                   scale=history["spec"]["rate"],clustered=history["spec"]["clustered"])
        arms = read_arms(src,view,case,files)
        signature = digest(src/"verified.json")
        observations[view] = case.restrict(common).truth
        seeds = arms["seq","control"][0]
        rates = {t:p if view in ("both","dropout") else 1. for t,p in history["detection"].items()}
        occ,sig = loss_signal(seeds,case.owners,rates)
        results["taxa"].extend(dict(**tag,**r) for r in occ)
        results["signal"].append(dict(**tag,**sig))
        root = src/f"{view}-seq-control"
        comp = connected(root/"out"/WORKING/"orthohmm_edges.txt",case.owners)
        scores = hits(root,case.owners)
        for (mode,arm), product in arms.items():
            base = src/f"{view}-{mode}-{arm}"
            row = read(base/"status.json")
            results["availability"].append(dict(**tag, mode=mode, arm=arm,
                status=row["status"],wall_s=row["wall_s"],cpu_s=row["cpu_s"],
                max_process_kib=row["max_process_kib"],job=read(src/"verified.json")["job"],
                source=signature))
            if product is None:
                continue
            groups,calls = product
            candidates = (labels(base/"out"/WORKING/"phylogeny_candidate_superfamilies.txt",
                           case.owners) if mode=="phy" else None)
            if mode=="phy" and any(groups[x]!=groups[y] for x,y in calls):
                raise ValueError("Pair escaped reported group")
            for scope,test in (("observed",case),("shared",case.restrict(common))):
                stamp = dict(**tag,mode=mode,arm=arm,scope=scope,genes=len(test.owners))
                predicted = subset(calls,test.owners)
                score = measures(predicted,test.truth,test.owners)
                cut = paths(test.truth,predicted,groups,candidates,seeds,comp,scores)
                if sum(cut.values())!=score["fn"]:
                    raise ValueError("Lost-pair classification")
                results["metrics"].append(dict(**stamp,**score,
                    **test.partition_counts(groups),**test.strata(predicted),**cut))
                reference = arms[mode,"control"]
                if arm=="R138" and reference is not None:
                    before = subset(reference[1],test.owners)
                    results["deltas"].append(dict(**stamp,**changes(before,predicted,test.truth)))
    if len(observations)!=4 or any(p!=observations["both"] for p in observations.values()):
        raise ValueError("Different truth on the shared universe")


def run(dest, src):
    dest.mkdir()
    data = defaultdict(list)
    timings = {}
    with timed(timings,"audit"):
        for path in src:
            print(path.name, flush=True)
            assess(path,data)
    for key,rows in data.items():
        table(dest/(key+".tsv"),rows)
    write(dest/"verified.json",dict(job=os.environ.get("SLURM_JOB_ID"),clock=timings,
          source={p.name:digest(p/"verified.json") for p in src},driver=digest(__file__),
          files={p.name:digest(p) for p in sorted(dest.iterdir())}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("runs",nargs="+")
    arg = parser.parse_args()
    root = Path(os.environ["OH_JOINT"])
    run(root/arg.output,[root/s for s in arg.runs])
