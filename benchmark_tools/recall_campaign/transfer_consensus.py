"""R250b. Keep R133 native calls, veto new proposals touching cross-group calls."""
import os
import sys

import numpy as np
from numba import set_num_threads
from Bio import Phylo

from copy_method import blocked_roots,protect
from joint_witness import reserve
from simulate_consensus import (POLICY,LIB,trial,verify,data,propose,domains,pipeline,
                                ancestral_table,families,membership_score,differences)
from common import HERE,REC,WORKING,PHY,read,digest,write,timed,task_cpus
from panel import rows
from report import table


def representatives(g):
    minimum = np.full(len(g),len(g))
    np.minimum.at(minimum,g,np.arange(len(g)))
    return minimum[g]


def guarded(g,sp,prior,lca,db,clock):
    blocked,within = blocked_roots(g,prior)
    groups,extra,joins = propose(g,sp,within,lca,db,clock)
    eligible = protect(g,blocked,extra)
    new,calls,count,_ = reserve(g,[eligible])
    a,b = np.divmod(calls,len(g))
    if (np.any(new[a]!=new[b]) or np.any(blocked[g[a]]|blocked[g[b]])
            or np.intersect1d(calls,prior).size):
        raise ValueError("Invalid new pair")
    if len(calls)==len(extra) and (not np.array_equal(representatives(new),representatives(groups))
                                   or count!=joins):
        raise ValueError("Control projection changed")
    return new,calls,count,dict(crossing=len(prior)-len(within),protected=int(blocked.sum()),
                                excluded=len(extra)-len(calls))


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
    groups,extra,n,details = guarded(g,sp,prior,lca,db,clock)
    revised = np.sort(np.r_[prior,extra])
    f = families(names,raw)
    common = dict(stage=stage,condition=row["condition"],seed=int(row["seed"]),genes=len(sp),
             joins=n,added=len(extra),**details)
    return [dict(**common,endpoint="native",**differences(trial.summary(revised,truth),before)),
            dict(**common,endpoint="ancestral",**differences(membership_score(groups,f),membership_score(g,f)))],clock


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
    if expected or i+1!=105 or len(results)!=196:
        raise ValueError("Incomplete simulation screen")
    table(dest/"scores.tsv",results)
    verify()
    write(dest/"verified.json",dict(dataset="dev",policy=POLICY,job=os.environ["SLURM_JOB_ID"],
        clock=clock,detail=sub,source=digest(source),code=digest(__file__),legacy=digest(HERE/"simulate_consensus.py"),
        safeguard=digest(HERE/"copy_method.py"),
        lib=digest(LIB),files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
