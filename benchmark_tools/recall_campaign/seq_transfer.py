"""R422. Explicit Seq pair panel on exposed cases with two independent stored controls."""
import os
from statistics import mean
import sys

import numpy as np
import simulate_spaced as old
from seq_dual import RULE,dual
from seq_partners import proposals,policies
from seq_pair_score import restrict
from common import REC,digest,read,timed,write
from family_space import admissible,compact
from panel import rows
from reference import contains
from report import table
from scores import group_stats
from scope import composition
from stress_cli import validate

MEASURES = ("precision","recall","f1")
COUNTS = ("tp","fp","fn")
trial = old.trial


def prior(run,item,policy):
    root = REC/f"results/{run}-dev"
    if read(root/"verified.json")["files"][item]!=digest(root/item):
        raise ValueError("Missing control")
    controls = {}
    for r in rows(root/item):
        if r["mode"]!="seq" or r["experiment"]!=policy:
            continue
        key = r["stage"],r["condition"],int(r["seed"])
        if key in controls:
            raise ValueError("Duplicate control")
        controls[key] = {k:int(r[k]) for k in COUNTS}
    if len(controls)!=105:
        raise ValueError("Control universe")
    return controls


def compare(truth,before,called,keys,evidence):
    base = trial.summary(before,truth)
    if not contains(called,before).all():
        raise ValueError("Positive mechanism removed a pair")
    union = trial.summary(called,truth)
    in_base = contains(before,keys)
    correct = contains(truth,keys)
    for label,mask in [("closure",np.zeros(len(keys),bool)),*policies(evidence)]:
        actual = restrict(called,keys[mask])
        result = trial.summary(actual,truth)
        lost = int((correct & in_base & mask).sum())
        removed = int((~correct & in_base & mask).sum())
        if (union["tp"]-result["tp"]!=int((mask&correct).sum()) or
                union["fp"]-result["fp"]!=int((mask&~correct).sum())):
            raise ValueError("Veto mismatched explicit scoring")
        yield dict(policy=label,**result,lost_tp=lost,removed_fp=removed,
                   added_tp=result["tp"]-base["tp"]+lost,added_fp=result["fp"]-base["fp"]+removed,
                   veto_tp=union["tp"]-result["tp"],veto_fp=union["fp"]-result["fp"],
                   **{"d_"+k:result[k]-base[k] for k in MEASURES})


def case(stage,folder,row,controls):
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,folder)
    seed = int(row["seed"])
    key = stage,row["condition"],seed
    root = folder/f"{row['condition']}_{seed}"/"seq"
    hit,source = old.inputs(root,pre,sp,lengths)
    leaders = trial.rec.evidence.leaders(sp,*source)
    if any(not np.array_equal(a,b) for a,b in zip(leaders,h,strict=True)):
        raise ValueError("Different secondary rankings")
    primary,can,_,_ = arms["seq"]
    plan = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=False)
    combined,_ = plan.recover(primary)
    g = compact(trial.cores.separate_cores(combined,sp,h))
    sizes,_,_,masks = composition(g,sp)
    f = old.model.features(sp,g,admissible(g,pre,can,primary),masks,sizes,lengths,hit,source)
    merged,added,joins = dual(g,sp,f)
    ref,calls = trial.closure(g,sp),trial.closure(merged,sp)
    if len(calls)-len(ref)!=added:
        raise ValueError("Expected additive join")
    for counts,expected in zip((ref,calls),controls,strict=True):
        c = trial.summary(counts,truth)
        if {k:c[k] for k in COUNTS}!=expected.pop(key):
            raise ValueError("Different controls")
    keys,evidence,_ = proposals(merged,sp,source[0],group_stats(merged,sp))
    for record in compare(truth,ref,calls,keys,evidence):
        yield dict(stage=stage,seed=seed,condition=key[1],joins=joins,**record)


def strata(results):
    groups = {}
    seen = set()
    for r in results:
        key = r["stage"],r["condition"],r["policy"]
        marker = (*key,r["seed"])
        if marker in seen:
            raise ValueError("Duplicate exposed case")
        groups.setdefault(key,[]).append(r)
        seen.add(marker)
    for (stage,condition,label),part in sorted(groups.items()):
        dx = {"d_"+k:mean(r["d_"+k] for r in part) for k in MEASURES}
        low = min(r["d_f1"] for r in part)
        yield dict(stage=stage,condition=condition,policy=label,cases=len(part),
                   eligible=min(dx.values())>=0 and low>=-.005,worst_f1=low,**dx,
                   **{k:sum(r[k] for r in part) for k in
                      ("lost_tp","removed_fp","added_tp","added_fp","veto_tp","veto_fp")})


def run(dest):
    validate()
    dest.mkdir()
    controls = prior("R133","scores.tsv","unrestricted"),prior("R187c","cases.tsv",RULE)
    results,clock = [],{}
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Unexpected exposure")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            results.extend(case(stage,folder,row,controls))
    if any(controls) or len(clock)!=105 or len(results)!=105*17:
        raise ValueError("Missing cases")
    table(dest/"scores.tsv",results)
    table(dest/"summary.tsv",list(strata(results)))
    write(dest/"verified.json",dict(dataset="dev",clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),policy=RULE,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
