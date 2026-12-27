"""R587: first locked copy-coalescence interventions, exposed cases only."""
import os
import sys
import time

import numpy as np

import screen_coalescence as sc
import simulate_influence as si
from common import HERE,REC,digest,read,timed,write
from panel import rows
from report import table

ti,cc,trial = sc.ti,sc.cc,si.trial


def lock():
    policies,stamps = {},{}
    for label,mode in (("R585","seq"),("R586","phy")):
        path = HERE/(label+"_screen.tsv")
        records = list(rows(path))
        if {r["experiment"] for r in records}!={m+"."+s for m in cc.METHODS for s in cc.STYLES}:
            raise ValueError("Different registered policy set")
        source = {r["dataset"]:r["sha256"] for r in rows(HERE/(label+"_jobs.tsv"))}
        if set(source)!={"ob","qfo","three"}:
            raise ValueError("Missing datasets")
        for ds,stamp in source.items():
            parent = REC/f"results/{label}-{ds}/verified.json"
            data = read(parent)
            if (data["mode"]!=mode or data["code"]!=digest(sc.__file__) or stamp!=digest(parent)
                    or data["source"]!=digest(REC/f"results/R584-{ds}/verified.json")):
                raise ValueError("Invalid projection")
        code = sc.choose(records)
        if code:
            policies[mode] = code
        stamps[label] = digest(path)
    if not policies:
        raise ValueError("No nominated rules")
    return policies,stamps


def project(code,g,sp,owner,hits):
    style = code.split(".",1)[1]
    roots,ok = cc.checks(g,sp,owner,cc.adjacent(g,owner,[hits]))
    guarded = cc.apply(owner,roots,ok,style)
    if not np.array_equal(owner[guarded],owner):
        raise ValueError("Outside original nomination")
    return guarded[g],len(roots),int(ok[:,cc.STYLES.index(style)].sum())


def recover(code,mode,sp,g,primary,can,initial,hits):
    selector = "targeted."+code.split(".")[0]+".only.all"
    proposal = si.infer(selector,mode,sp,g,primary,can,initial,hits)
    owner = np.full(int(g.max())+1,-1,np.int32)
    owner[g] = proposal
    if not np.array_equal(owner[g],proposal) or (owner<0).any():
        raise ValueError("Inconsistent source map")
    return project(code,g,sp,owner,hits)


def case(stage,folder,row,policies,baseline):
    key = stage,row["condition"],int(row["seed"])
    root = folder/f"{key[1]}_{key[2]}"/"seq"
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,folder)
    initial,hits,cost = si.signals("targeted",root,pre,sp,lengths,h,None)
    for mode,code in policies.items():
        if mode not in arms:
            continue
        primary,can,_,native = arms[mode]
        plan = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=mode=="phy")
        combined,_ = plan.recover(primary)
        if mode=="seq":
            g = ti.compact(trial.cores.separate_cores(combined,sp,h))
            calls = trial.closure(g,sp)
        else:
            g = ti.compact(combined)
            calls = np.sort(np.r_[native,ti.extra_pairs(len(g),primary,g,sp,np.arange(len(g)))])
        current = trial.summary(calls,truth)
        reference = baseline.pop((*key,mode))
        if not all(int(reference[k])==current[k] for k in ("tp","fp","fn")):
            raise ValueError("Control counts disagree")
        start,cpu = time.monotonic(),time.process_time()
        new,n,k = recover(code,mode,sp,g,primary,can,initial,hits)
        stats = dict(offered=n,accepted=k,project_s=time.monotonic()-start,project_cpu=time.process_time()-cpu)
        extra = ti.extra_pairs(len(g),g,new,sp,np.arange(len(g)))
        if not ti.stable(new,g).all() or ti.contains(calls,extra).any():
            raise ValueError("Not a pure addition")
        changed = np.sort(np.r_[calls,extra])
        if mode=="seq" and not np.array_equal(trial.closure(new,sp),changed):
            raise ValueError("Different pair sets")
        added = int(ti.contains(truth,extra).sum())
        result = trial.summary(changed,truth)
        if result["tp"]-current["tp"]!=added or result["fp"]-current["fp"]!=len(extra)-added:
            raise ValueError("Miscount")
        yield dict(stage=stage,condition=key[1],seed=key[2],mode=mode,policy=code,
             added_tp=added,added_fp=len(extra)-added,lost_tp=0,removed_fp=0,**result,
             **{"d_"+k:result[k]-current[k] for k in si.RATE},**stats,**cost)


def run(dest):
    ti.validate()
    policies,stamps = lock()
    path = REC/"results/R133-dev/scores.tsv"
    if digest(path)!=read(path.parent/"verified.json")["files"][path.name]:
        raise ValueError("Changed baseline")
    baseline = {(r["stage"],r["condition"],int(r["seed"]),r["mode"]):r for r in rows(path)
                if r["mode"] in policies and r["experiment"]==si.old.baseline(r["mode"])}
    expected = sum({"seq":105,"phy":98}[k] for k in policies)
    if len(baseline)!=expected:
        raise ValueError("Incomplete list")
    dest.mkdir()
    output,clock = [],{}
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Not an exposed panel")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            output.extend(case(stage,folder,row,policies,baseline))
    if baseline or len(clock)!=105 or len(output)!=expected:
        raise ValueError("Incomplete evaluation")
    table(dest/"cases.tsv",output)
    table(dest/"strata.tsv",list(si.strata(output)))
    ti.validate()
    write(dest/"verified.json",dict(dataset="dev",clock=clock,job=os.environ["SLURM_JOB_ID"],
        policies=policies,stamps=stamps,control=digest(path),code=digest(__file__),
        methods={m.__name__:digest(m.__file__) for m in (cc,sc,si)},
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
