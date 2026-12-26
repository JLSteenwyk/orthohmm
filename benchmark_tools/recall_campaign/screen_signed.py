"""R263: precision benefit and recall price of signed copy-lineage splits."""
import os
import sys
from statistics import mean
import time

import numpy as np

import signed_copies as split
import spaced_bridge as bridge
from common import HERE, REC, digest, timed, write
from family_space import compact
from followup import report
from panel import ENDPOINTS, rows
from reference import Dataset
from report import table
from scope import composition
from scores import Outcome, fragmentation, group_stats
from screen_combine import cache
from screen_islands import controls
from stress_cli import validate

JOIN = "winner_0.75_any"


def choices(f):
    yield "unsplit",np.empty(0,np.int32)
    if "parent" not in f:
        f = {k: np.empty(0,np.int32) for k in
             ("parent","shared","held","joint","lost","broad","unknown","gap")}
    evidence = (f["joint"]>=3)&(f["lost"]<=.10)
    for size in (3,6,10):
        for held in (0.,.8,1.):
            active = (f["shared"]>=size)&(f["held"]>=held)
            for policy,ok in (
                ("anchors",active), ("balanced",evidence), ("broad",evidence&(f["broad"]>=3)),
                ("strict",evidence&(f["lost"]<=.05)&(f["unknown"]==0)&(f["gap"]>=.02))):
                yield f"{policy}_{size}_{held}",f["parent"][active&ok]


def partitions(g,signs,joined,touched,cuts):
    if np.any(joined[~touched]!=g[~touched]):
        raise ValueError("Unreported join")
    joined_parents = np.zeros(g.max()+1,bool)
    joined_parents[g[touched]] = True
    if np.any(joined_parents[g]!=touched):
        raise ValueError("Partial bridge")
    for policy,parents in cuts:
        take = parents[~joined_parents[parents]]
        moved = (signs<0)&np.isin(g,take)
        if len(np.unique(g[moved]))!=len(take) or len(np.unique(g[~moved]))!=len(joined_parents):
            raise ValueError("Empty lineage")
        values = joined.copy()
        values[moved] += len(g)
        yield policy,values,dict(splits=len(take),blocked=len(parents)-len(take),moved=int(moved.sum()))


def arms(g,sp,f,proposals):
    if not np.array_equal(g,proposals["groups"]):
        raise ValueError("Parent label drift")
    n,_,_,masks = composition(g,sp)
    use,veto = next((a,b) for key,a,b in bridge.policies(f) if key==JOIN)
    merged,changed,extra,count = bridge.assemble(f,use,veto,g,n,masks)
    for prefix,current,touched,add,n_join in (
            ("base",g,np.zeros(len(g),bool),0,0),("bridge",merged,changed,extra,count)):
        for label,values,stats in partitions(g,proposals["signs"],current,touched,choices(proposals)):
            yield f"{prefix}_{label}",values,dict(joins=n_join,extra_pairs=add,**stats)


def guard(out,data,baseline):
    # Locked controls: all three axes of five endpoints, not just the mean.
    expected = {r["endpoint"]: tuple(float(r[k]) for k in ("precision","recall","f1"))
                for r in rows(HERE/"R186_scores.tsv") if r["mode"]=="seq" and r["experiment"]==JOIN}
    if data["base_unsplit"]!=baseline or data["bridge_unsplit"]!=expected:
        raise ValueError("Unreproduced R135/R186")
    best = mean(a[2] for a in expected.values())
    for r in out:
        arm = data[r["experiment"]]
        r["d_recall"] = mean(arm[k][1]-baseline[k][1] for k in ENDPOINTS)
        r["d_vs_bridge"] = r["mean_F1"]-best
        r["advance"] &= r["d_recall"]>0 and r["d_vs_bridge"]>0


def run(dataset,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = Dataset(dataset)
        old = controls(d)[-1]["seq"]
        g = compact(cache(d,"R135","seq")["groups"])
        chosen = [Outcome(r,groups=g) for r in d.refs]
        evidence = cache(d,"R186","seq")
        decisions = cache(d,"R262","decisions")
        expected = group_stats(g,d.sp)
    out = []
    with timed(clock,"screen"):
        start = time.monotonic(),time.process_time()
        uncut = None
        for tag,pred,events in arms(g,d.sp,evidence,decisions):
            cost = dict(wall_s=time.monotonic()-start[0],cpu_s=time.process_time()-start[1])
            stats = group_stats(pred,d.sp)
            if stats["groups"]!=expected["groups"]+events["splits"]-events["joins"]:
                raise ValueError("Split/join count discrepancy")
            if tag.endswith("_unsplit"):
                uncut = [Outcome(r,groups=pred) for r in d.refs]
            for r,control,previous,unsplit in zip(d.refs,old,chosen,uncut):
                result = Outcome(r,groups=pred)
                marginal = result.change(unsplit)
                if marginal["added_tp"] or marginal["added_fp"]:
                    raise ValueError("Splitting introduced additional pairs")
                out.append(dict(experiment=tag,mode="seq",endpoint=r.name,**result.summary,
                       **result.change(control),**stats,**fragmentation(r,pred),**events,
                       native=stats["cross_pairs"],**{"vs_selected_"+k:v for k,v in result.change(previous).items()},
                       **{"split_"+k:v for k,v in marginal.items()},**cost))
            start = time.monotonic(),time.process_time()
        table(dest/"scores.tsv",out)
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),split=digest(split.__file__),bridge=digest(bridge.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    if sys.argv[1]=="report":
        report("R263",["ob","three","qfo"],mode="seq",guard=guard)
    else:
        run(sys.argv[1],REC/"results"/sys.argv[2])
