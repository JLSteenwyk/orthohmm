"""R264. Test R263's fixed pass set on 105 exposed development simulations."""
from collections import defaultdict
import os
from statistics import mean
import sys
import numpy as np

import screen_signed as screen
from simulate_spaced import baseline,inputs
import screen_risk as trial
from backbone import backbone
from common import HERE,REC,digest,read,write,timed
from family_space import compact,admissible
from panel import rows
from report import table
from scope import composition
from stress_cli import validate


def paired_controls():
    checks = {}
    for name,tag in (("R133",baseline("seq")),("R187c",screen.JOIN)):
        path = REC/f"results/{name}-dev"
        tsv = path/("scores.tsv" if name=="R133" else "cases.tsv")
        if digest(tsv)!=read(path/"verified.json")["files"][tsv.name]:
            raise ValueError("Changed controls")
        checks[name] = {(r["stage"],r["condition"],int(r["seed"])): tuple(int(r[v]) for v in ("tp","fp","fn"))
            for r in rows(tsv) if r["experiment"]==tag and r["mode"]=="seq"}
    if len(checks["R133"])!=105 or checks["R133"].keys()!=checks["R187c"].keys():
        raise ValueError("Broken simulation panel")
    return checks


def proposals(g,sp,h):
    signs,records,scope = screen.split.prepare(g,sp,h,*backbone(g,sp,h))
    return dict(groups=g,signs=signs,
                **{k:np.array([r[k] for r in records]) for k in (records[0] if records else {})})


def case(stage,folder,row,checks,roster):
    pre,before,sp,lengths,h,truth = trial.simulated(row,stage,folder)
    root = folder/f"{row['condition']}_{row['seed']}"/"seq"
    hit,prior = inputs(root,pre,sp,lengths)
    if any(not np.array_equal(a,b) for a,b in zip(h,trial.rec.evidence.leaders(sp,*prior))):
        raise ValueError("Different HMM ranks")
    primary,can,_,_ = before["seq"]
    plan = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=False)
    combined,_ = plan.recover(primary)
    g = compact(trial.cores.separate_cores(combined,sp,h))
    sizes,_,_,masks = composition(g,sp)
    f = screen.bridge.features(sp,g,admissible(g,pre,can,primary),masks,sizes,lengths,hit,prior)
    key = (stage,row["condition"],int(row["seed"]))
    original = None
    bridge = None
    for name,pred,stats in screen.arms(g,sp,f,proposals(g,sp,h)):
        fixed = {"base_unsplit":"R133","bridge_unsplit":"R187c"}.get(name)
        if not fixed and name not in roster:
            continue
        result = trial.summary(trial.closure(pred,sp),truth)
        if fixed:
            if tuple(result[k] for k in ("tp","fp","fn"))!=checks[fixed].pop(key):
                raise ValueError("Control mismatch: "+name)
            if fixed=="R133":
                original = result
            else:
                bridge = result
                yield dict(stage=stage,seed=key[-1],condition=key[1],
                           **{"base_"+k:v for k,v in original.items()},**bridge)
            continue
        if result["tp"]>bridge["tp"] or result["fp"]>bridge["fp"]:
            raise ValueError("Split added pairs")
        yield dict(stage=stage,seed=key[-1],condition=key[1],experiment=name,**stats,**result,
            **{"d_"+k:v-original[k] for k,v in result.items()},
            **{"split_"+k:v-bridge[k] for k,v in result.items()})


def evaluate(data,roster):
    by = defaultdict(list)
    for r in data:
        by[r["experiment"],r["stage"],r["condition"]].append(r)
    conditions = []
    for (rule,stage,scenario),records in by.items():
        n = len(records)
        if len({r["seed"] for r in records})!=n or n!={"dev":10,"validation":5}[stage]:
            raise ValueError("Different simulation design")
        conditions.append(dict(experiment=rule,stage=stage,condition=scenario,n=n,
            activated=sum(r["splits"]>0 for r in records),splits=sum(r["splits"] for r in records),
            **{k:mean(r[k] for r in records) for k in ("d_precision","d_recall","d_f1","split_f1")},
            **{k:sum(r[k] for r in records) for k in ("split_tp","split_fp")}))
    totals = []
    for name in roster:
        c = [r for r in conditions if r["experiment"]==name]
        if len(c)!=14:
            raise ValueError("Incomplete conditions")
        ok = all(r["d_precision"]>=0 and r["d_f1"]>=0 for r in c)
        active = sum(r["activated"] for r in c)
        totals.append(dict(experiment=name,point_gate=ok,active_cases=active,advance=ok and active>0,
            splits=sum(r["splits"] for r in c),failed=sum(r["d_f1"]<0 or r["d_precision"]<0 for r in c),
            min_dp=min(r["d_precision"] for r in c),min_df=min(r["d_f1"] for r in c),
            split_tp=sum(r["split_tp"] for r in c),split_fp=sum(r["split_fp"] for r in c)))
    return conditions,totals


def run(dest):
    validate()
    dest.mkdir()
    clock = {}
    roster = [r["experiment"] for r in rows(HERE/"R263_screen.tsv") if r["advance"]=="True"]
    if len(set(roster))!=len(roster) or any(not k.startswith("bridge_") for k in roster):
        raise ValueError("Unexpected candidates")
    checks = paired_controls()
    data = []
    controls = []
    for stage,folder,row in trial.sim_cases():
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            ctl,*records = case(stage,folder,row,checks,roster)
            controls.append(ctl)
            data.extend(records)
    if any(checks.values()) or len(controls)!=105:
        raise ValueError("Missing controls")
    conditions,totals = evaluate(data,roster)
    for name,values in (("cases",data),("conditions",conditions),("summary",totals),("controls",controls)):
        table(dest/(name+".tsv"),values)
    write(dest/"verified.json",dict(dataset="dev",clock=clock,job=os.environ["SLURM_JOB_ID"],
        source=digest(__file__),choices=digest(HERE/"R263_screen.tsv"),split=digest(screen.split.__file__),
        screen=digest(screen.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
