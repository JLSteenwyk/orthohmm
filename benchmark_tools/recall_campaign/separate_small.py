"""R257. Validate P pair rules against the R250b small-panel membership contrast."""
import os
import sys

import numpy as np
from numba import set_num_threads
from Bio import Phylo

from transfer_consensus import (POLICY,LIB,trial,verify,data,guarded,domains,pipeline,
                                ancestral_table,families,membership_score,differences)
from separate_calls import issue,ARMS
from common import HERE,REC,WORKING,PHY,read,digest,write,timed,task_cpus
from panel import rows
from report import table


def scores(on,sp,h,raw,w,full,truth,shared):
    before = trial.summary(raw,truth)
    for label,add in issue(on,sp,h,w,full):
        native = np.sort(np.r_[raw,add])
        if len(native) and np.any(np.diff(native)<=0):
            raise ValueError("Duplicate")
        yield dict(**shared,experiment=label,added=len(add),
                   **differences(trial.summary(native,truth),before))


def parity(scores,reference):
    lookup = {(r["stage"],r["condition"],int(r["seed"])):r for r in reference if r["endpoint"]=="native"}
    observed = set()
    for r in scores:
        key = r["stage"],r["condition"],int(r["seed"])
        k = key+(r["experiment"],)
        if k in observed:
            raise ValueError("Duplicate outcome")
        observed.add(k)
        old = lookup[key]
        expected = ["joins","crossing","protected","excluded","control_tp","control_fp","control_fn"]
        if r["experiment"]=="WP":
            expected.extend(["added","tp","fp","fn"])
        if any(int(r[field])!=int(old[field]) for field in expected):
            raise ValueError("Different P result")
    if observed!={k+(label,) for k in lookup for label in ARMS}:
        raise ValueError("Incomplete contrast")
    return True


def simulate(stage,base,row,expected):
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,base)
    if "phy" not in arms:
        return [],{}
    phy,can,_,orig = arms["phy"]
    if domains(pre,can,sp)[1].any():
        raise ValueError("Unexpected split family")
    g,_ = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True).recover(phy)
    added = trial.extra_pairs(len(sp),phy,g,sp,np.arange(len(g)))
    prior = np.sort(np.r_[orig,added])
    before = trial.summary(prior,truth)
    key = stage,row["condition"],int(row["seed"])
    if tuple(before[k] for k in ("tp","fp","fn"))!=expected.pop(key):
        raise ValueError("R133 control changed")
    label,raw,*_ = trial.case_inputs(row,stage)
    folder = base/label
    names = (folder/"seq"/"out"/WORKING/"high_sensitivity_checkpoint"/"gene_names.txt").read_text().splitlines()
    db = data(names,folder/"seq")
    if not np.array_equal(lengths,db.lengths):
        raise ValueError("Gene length or order changed")
    tree = Phylo.read(folder/"phy"/"out"/PHY/"species_tree.rooted.nwk","newick")
    seq = folder/"phy"/"input"
    mapping = pipeline._load_sequence_data(str(seq),sorted(p.name for p in seq.iterdir()))[1]
    lca = ancestral_table(tree,{int(sp[i]):mapping[k] for i,k in enumerate(names)})
    clock = {}
    _,extra,n,details = guarded(g,sp,prior,lca,db,clock)
    shared = dict(stage=stage,condition=row["condition"],seed=int(row["seed"]),genes=len(sp),joins=n,**details)
    return list(scores(g,sp,h,prior,np.empty(0,np.int64),extra,truth,shared)),clock


def run(dest):
    verify()
    set_num_threads(1)
    if task_cpus()!=1 or digest(LIB)!=read(REC/"results/R229-ob/verified.json")["lib"]:
        raise ValueError("Unexpected resources or kernel")
    dest.mkdir()
    path = REC/"results/R133-dev"
    source = path/"scores.tsv"
    if digest(source)!=read(path/"verified.json")["files"]["scores.tsv"]:
        raise ValueError("Prior simulation control changed")
    expected = {(r["stage"],r["condition"],int(r["seed"])):tuple(int(r[k]) for k in ("tp","fp","fn"))
        for r in rows(source) if r["mode"]=="phy" and r["experiment"]=="few_and_unseen"}
    clock = {}
    results = []
    sub = {}
    for i,(stage,folder,row) in enumerate(trial.sim_cases()):
        if stage not in ("dev","validation"):
            raise ValueError("Unexposed data")
        key = f"{stage}_{row['condition']}_{row['seed']}"
        with timed(clock,key):
            replays,sub[key] = simulate(stage,folder,row,expected)
            results.extend(replays)
    if expected or i+1!=105 or len(results)!=98*len(ARMS):
        raise ValueError("Incomplete simulation screen")
    prev = REC/"results/R250b-dev"
    locked = prev/"scores.tsv"
    if digest(locked)!=read(prev/"verified.json")["files"][locked.name]:
        raise ValueError("Changed parent")
    parity(results,rows(locked))
    table(dest/"scores.tsv",results)
    verify()
    write(dest/"verified.json",dict(dataset="dev",policy=POLICY,job=os.environ["SLURM_JOB_ID"],
        clock=clock,detail=sub,source=digest(source),code=digest(__file__),legacy=digest(HERE/"simulate_consensus.py"),
        safeguard=digest(HERE/"transfer_consensus.py"),issue=digest(HERE/"separate_calls.py"),
        parent=digest(locked),
        lib=digest(LIB),files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
