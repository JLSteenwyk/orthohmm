"""R621. Exposed histories for the single qualifying Seq choice."""
import os
import sys
import time

import numpy as np
import sync_screen as screen
import simulate_influence as sim
from common import REC, HERE, digest, read, timed, write
from report import table
from panel import rows

ti,trial,sr = screen.ti,sim.trial,screen.sr
RULE = "clear0.pair.slot"


def verify():
    proof = {}
    for run,mode,choice in (("R619","seq",RULE),("R620","phy",None)):
        for ds in ("ob","three","qfo"):
            folder, proof[run+ds] = sr.prior(run,ds)
            info = read(folder/"verified.json")
            if info["code"]!=digest(screen.__file__) or info["parent"]!=screen.inputs(ds)[1]:
                raise ValueError("Projection changed")
        path = HERE/(run+"_screen.tsv")
        items = list(rows(path))
        if screen.select(items)!=choice or len(items)!=48:
            raise ValueError("Wrong nomination for "+mode)
        proof[run] = digest(path)
    return proof


def predict(g,sp,initial,h):
    start, cpu = time.monotonic(), time.process_time()
    src = sr.sources(sp,g,initial,initial)
    # The selected variant uses only the original clear unilateral votes
    # retained by both endpoints; do not calculate the later rounds.
    anchor = sr.sync.anchor(sp,h,sr.sync.FLOORS["clear"])
    obs = sr.sync.encode(sp,anchor,anchor,anchor,0)
    data = screen.sc.conflict(sp,src,obs,screen.sc.anchor_input(sp,g,obs["keys"]))
    choice = "pair.slot"
    owner = next(v for k,v in screen.versions(len(src["size"]),data) if k==choice)
    raw,_,_,_ = sr.propose(src,obs)
    new = owner[g]
    if not ti.stable(new,g).all() or not ti.stable(raw[g],new).all():
        raise ValueError("Not restricted to R617 nominations")
    return new,dict(projection_wall=time.monotonic()-start,projection_cpu=time.process_time()-cpu,
                    offers=int(data["best"].sum()),admitted=int(np.sum(owner!=np.arange(len(owner)))))


def case(stage,folder,row,baseline):
    pre, arms, sp, lengths, h, truth = trial.simulated(row,stage,folder)
    primary,can,_,_ = arms["seq"]
    if not np.array_equal(pre,primary) or not np.array_equal(primary,can):
        raise ValueError("Unexpected exposure control")
    plan = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=False)
    joined,_ = plan.recover(primary)
    g = ti.compact(trial.cores.separate_cores(joined,sp,h))
    calls = trial.closure(g,sp)
    initial = trial.summary(calls,truth)
    control = baseline.pop((stage,row["condition"],int(row["seed"])))
    if any(int(control[k])!=initial[k] for k in ("tp","fp","fn")):
        raise ValueError("Unverified R133")
    new,cost = predict(g,sp,primary,h)
    extra = ti.extra_pairs(len(g),g,new,sp,np.arange(len(g)))
    changed = trial.closure(new,sp)
    if not np.array_equal(changed,np.sort(np.r_[calls,extra])):
        raise ValueError("Not additive")
    added = int(ti.contains(truth,extra).sum())
    result = trial.summary(changed,truth)
    if result["tp"]-initial["tp"]!=added or result["fp"]-initial["fp"]!=len(extra)-added:
        raise ValueError("Incorrect truth accounting")
    return dict(stage=stage,condition=row["condition"],seed=int(row["seed"]),mode="seq",policy=RULE,
         added_tp=added,added_fp=len(extra)-added,lost_tp=0,removed_fp=0,**result,
         **{"d_"+k:result[k]-initial[k] for k in sim.RATE},**cost)


def passed(summary):
    return (len(summary)==14 and all(v["passed"] in (True,"True") for v in summary)
            and {v["stage"] for v in summary if int(v["active"])}=={"dev","validation"})


def run(dest):
    ti.validate()
    proofs = verify()
    path = REC/"results/R133-dev/scores.tsv"
    if digest(path)!=read(path.parent/"verified.json")["files"][path.name]:
        raise ValueError("R133 changed")
    baseline = {(r["stage"],r["condition"],int(r["seed"])):r for r in rows(path)
                if r["mode"]=="seq" and r["experiment"]==sim.old.baseline("seq")}
    if len(baseline)!=105:
        raise ValueError("Incomplete control")
    dest.mkdir()
    clock, result = {}, []
    for stage,folder,item in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Not a development exposure")
        with timed(clock,f"{stage}_{item['condition']}_{item['seed']}"):
            result.append(case(stage,folder,item,baseline))
    if baseline or len(result)!=105:
        raise ValueError("Incomplete exposure roster")
    summary = list(sim.strata(result))
    table(dest/"cases.tsv",result)
    table(dest/"strata.tsv",summary)
    ti.validate()
    write(dest/"verified.json",dict(dataset="dev",clock=clock,job=os.environ["SLURM_JOB_ID"],
        policy=RULE,advance=passed(summary),sources=proofs,control=digest(path),code=digest(__file__),
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
