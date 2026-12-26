"""R419: compare actual explicit calls with unchanged Seq closure, separately from group sweeps."""
from copy import deepcopy
import os
from statistics import mean
import sys

import numpy as np

from seq_partners import policies
from seq_ambiguity import closure
from common import HERE,REC,digest,timed,write
from checkpoints import compose,CHECKPOINTS
from panel import ENDPOINTS,rows,aggregate,load
from reference import Dataset
from report import table,baseline_panel
from scores import Outcome,group_stats
from screen_combine import cache
from stress_cli import validate

SEQ = "OrthoHMM2-Seq"


def restrict(pairs,keys):
    loc = np.searchsorted(pairs,keys)
    if (np.any(np.diff(keys)<=0) or np.any(loc==len(pairs)) or
            not np.array_equal(pairs[loc],keys)):
        raise ValueError("Invalid subset")
    keep = np.ones(len(pairs),bool)
    keep[loc] = False
    return pairs[keep]


def gate(arm,panels):
    historic,baseline,control = panels
    p = [updated[0]-panel[SEQ][k][0] for panel in panels for k,updated in arm.items()]
    f = [updated[2]-panel[SEQ][k][2] for panel in panels for k,updated in arm.items()]
    dr = [arm[k][1]-control[SEQ][k][1] for k in ENDPOINTS]
    db = [arm[k][1]-baseline[SEQ][k][1] for k in ENDPOINTS]
    before = aggregate(control)[SEQ]
    trial = deepcopy(control)
    trial[SEQ] = arm
    after = aggregate(trial)[SEQ]
    delta = after["mean_F1"]-before["mean_F1"]
    ok = (min(p)>=0 and min(f)>=0 and mean(dr)>=0 and min(db)>=0 and mean(db)>0 and
          sum(v>=.02 for v in db)>=2 and max(db[:3])>=.02 and delta>=.002 and
          after["mean_rank"]<aggregate(baseline)[SEQ]["mean_rank"])
    return dict(pass_points=ok,dmean=delta,dmean_r=mean(dr),min_dr=min(dr),
                min_db=min(db),min_dp=min(p),min_df=min(f),**after)


def score(d,bundle,panels,new_control=None):
    groups,keys,evidence = (bundle[k] for k in ("groups","keys","evidence"))
    initial = cache(d,"R135","seq")["groups"]
    if new_control is None:
        if not np.array_equal(initial,groups):
            raise ValueError("Different Seq group predictions")
        new_control = panels[-1][SEQ]
    stats = group_stats(groups,d.sp)
    pairs = closure(groups,d.sp,stats["cross_pairs"])
    frozen = {r.name:Outcome(r,groups=initial) for r in d.refs}
    original = {r.name:Outcome(r,groups=groups) for r in d.refs}
    for k,item in original.items():
        if item.score!=new_control[k] or frozen[k].score!=panels[-1][SEQ][k]:
            raise ValueError((k,item.score,new_control[k]))
    values,report = [],[]
    trials = [("closure",np.zeros(len(keys),bool)),*policies(evidence)]
    for label,mask in trials:
        calls = restrict(pairs,keys[mask])
        arm = new_control.copy()
        for ref in d.refs:
            k = ref.name
            result = Outcome(ref,pairs=calls)
            delta = result.change(frozen[k])
            effect = result.change(original[k])
            if (effect["added_tp"] or effect["added_fp"] or
                    (label=="closure" and (effect["lost_tp"] or effect["removed_fp"]))):
                raise ValueError((k,label))
            arm[k] = result.score
            values.append(dict(policy=label,endpoint=k,closure=len(pairs),calls=len(calls),
                removed=len(pairs)-len(calls),**result.summary,**delta,
                veto_tp=effect["lost_tp"],veto_fp=effect["removed_fp"]))
        report.append(dict(policy=label,closure=len(pairs),calls=len(calls),**gate(arm,panels)))
    return values,report


def read_proposals(d,run):
    root = REC/f"results/{run}-{d.name}"
    record, = (r for r in rows(HERE/f"{run}_jobs.tsv") if r["dataset"]==d.name)
    if digest(root/"verified.json")!=record["sha256"]:
        raise ValueError("New receipts")
    return cache(d,run,"proposals")


def evaluate(dest,run):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        base = baseline_panel()
        control = compose(base,CHECKPOINTS["R134-supported"])
        d = Dataset("qfo")
        bundle = read_proposals(d,run)
    with timed(clock,"score"):
        values,report = score(d,bundle,(load(),base,control))
        for v in values:
            if v["policy"]!="alternative":
                continue
            for typ,k in (("true","veto_tp"),("false","veto_fp")):
                a, = (r for r in rows(HERE/"R417_ambiguity.tsv") if r["endpoint"]==v["endpoint"] and
                      r["duplicated_sides"]=="-1" and r["classification"]==typ)
                if v[k]!=int(a["both_stronger"]):
                    raise ValueError("Changed alternative opportunity")
        table(dest/"scores.tsv",values)
        table(dest/"comparison.tsv",report)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],
         code=digest(__file__),clock=clock,inputs=digest(HERE/f"{run}_jobs.tsv"),
         files={k:digest(dest/k) for k in ("scores.tsv","comparison.tsv")}))


if __name__=="__main__":
    evaluate(REC/"results"/sys.argv[1],sys.argv[2])
