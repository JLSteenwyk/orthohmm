"""R271. Falsification on known small simulations; no optimizing on masked or holdout data."""
from collections import defaultdict
import os
from statistics import mean
import sys
from types import SimpleNamespace

import numpy as np

import combined_corners as cc
from common import REC,HERE,WORKING,digest,read,timed,write
from panel import rows
from reference import contains
from report import table
from screen_graft import mapping
import screen_risk as trial
from simulate_spaced import baseline
from stress_cli import validate
from teacher_evidence import domains


def menu():
    return sorted(set([cc.NATIVE]+cc.choices(require_gain=True)+cc.choices()[:1]))


def reference():
    folder = REC/"results/R133-dev"
    if digest(folder/"scores.tsv")!=read(folder/"verified.json")["files"]["scores.tsv"]:
        raise ValueError("Control changed")
    return {(r["stage"],r["condition"],int(r["seed"])):tuple(int(r[k]) for k in ("tp","fp","fn"))
                for r in rows(folder/"scores.tsv") if r["mode"]=="phy" and r["experiment"]==baseline("phy")}


def simulate(stage,base,row,expected,tags):
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,base)
    if "phy" not in arms:
        return []
    phy,can,_,calls = arms["phy"]
    if domains(pre,can,sp)[1].any():
        raise ValueError("R276 external intervention may be active")
    g,_ = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True).recover(phy)
    added = trial.extra_pairs(len(sp),phy,g,sp,np.arange(len(g)))
    prior = np.sort(np.r_[calls,added])
    before = trial.summary(prior,truth)
    key = stage,row["condition"],int(row["seed"])
    if tuple(before[k] for k in ("tp","fp","fn"))!=expected.pop(key):
        raise ValueError("Different R133 control")
    root = base/f"{key[1]}_{key[2]}"/"phy"
    cp = root/"out"/WORKING/"high_sensitivity_checkpoint"
    names = (cp/"gene_names.txt").read_text().splitlines()
    ids = {g:i for i,g in enumerate(names)}
    if not np.array_equal(np.load(cp/"gene_to_species.npy"),sp):
        raise ValueError("Wrong input order")
    lca = mapping(SimpleNamespace(root=root,out=root/"out",ids=ids,sp=sp))
    data = cc.select(tags,lambda kind:cc.inputs(g,prior,h,sp,lca,kind))
    out = []
    for tag,extra in data.items():
        final = np.sort(np.r_[prior,extra])
        metric = trial.summary(final,truth)
        tp = int(contains(truth,extra).sum())
        if metric["tp"]-before["tp"]!=tp or metric["fp"]-before["fp"]!=len(extra)-tp:
            raise ValueError("Nonadditive intervention")
        out.append(dict(stage=stage,condition=key[1],seed=key[2],experiment=tag,shattered=0,
            **metric,**{"d_"+k:v-before[k] for k,v in metric.items()},added=len(extra),
            marginal_precision=tp/len(extra) if len(extra) else None))
    return out


def aggregates(data,eligible):
    cells = defaultdict(list)
    for r in data:
        cells[r["experiment"],r["stage"],r["condition"]].append(r)
    strata = []
    for (name,stage,scenario),a in cells.items():
        if len(a)!=len({r["seed"] for r in a}):
            raise ValueError("Repeated condition")
        tp = sum(r["d_tp"] for r in a)
        fp = sum(r["d_fp"] for r in a)
        strata.append(dict(experiment=name,stage=stage,condition=scenario,n=len(a),
            active=sum(r["added"]>0 for r in a),tp=tp,fp=fp,
            marginal=tp/(tp+fp) if tp+fp else None,**{k:mean(r[k] for r in a)
            for k in ("d_precision","d_recall","d_f1")}))
    overall = []
    for name in sorted({r["experiment"] for r in strata}):
        local = [r for r in strata if r["experiment"]==name]
        if sum(r["n"] for r in local)!=98:
            raise ValueError("Incomplete inputs")
        active = sum(r["active"] for r in local)
        tp,fp = (sum(r[k] for r in local) for k in ("tp","fp"))
        failed = sum(r["d_precision"]<0 or r["d_f1"]<0 for r in local)
        overall.append(dict(experiment=name,cases=98,active=active,added_tp=tp,added_fp=fp,
            failed=failed,worst_dp=min(r["d_precision"] for r in local),
            worst_df=min(r["d_f1"] for r in local),ok=failed==0 and active>0,
            clears_R270=name in eligible,advance=name in eligible and failed==0 and active>0))
    return strata,overall


def run(dest):
    validate()
    dest.mkdir()
    clock = {}
    expected = reference()
    trials = menu()
    data = []
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Forbidden study panel")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            data.extend(simulate(stage,folder,row,expected,trials))
    if expected or len(clock)!=105 or len(data)!=len(trials)*98:
        raise ValueError("Simulations incomplete")
    strata,overview = aggregates(data,cc.choices(True))
    table(dest/"scores.tsv",data)
    table(dest/"strata.tsv",strata)
    table(dest/"summary.tsv",overview)
    write(dest/"verified.json",dict(dataset="dev",clock=clock,job=os.environ["SLURM_JOB_ID"],
        source=digest(__file__),method=digest(cc.__file__),screens=digest(HERE/"R270_screen.tsv"),
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
