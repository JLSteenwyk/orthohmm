"""R940. Veto costs and joint precision/recall checks on retained donor contacts."""
from types import SimpleNamespace

import numpy as np

from bridge_check import confirm
from bridge_panel import PHY, QFO, RATES, by_unit, panel, projections
from common import HERE
from endpoint_tables import keyed, values
from exchange_summary import balance, counts, interval, N
from matched_frontiers import score
from report import table
from scores import flatten
from validation_register import records


ORDER = ("raw","slots","unique","open","path_only","vacant")
SEED = 61937


def trace(label,r,history):
    n = int(r["proposals"])
    if label not in ("open","raw"):
        n -= int(r["occupied"])
    if label=="unique":
        n -= int(r["multi"])
    return transitions(label,r,history,n,label not in ("raw","slots"))


def transitions(label,r,history,n,pruned):
    steps = sorted((row for row in history if row["rule"]==label),key=lambda row:int(row["step"]))
    if pruned!=bool(steps):
        raise ValueError("Unexpected pruning history")
    for j,step in enumerate(steps,1):
        losses = [int(step[k]) for k in ("path","triple","both")]
        if min(losses)<0 or label=="path_only" and sum(losses[1:]):
            raise ValueError("Wrong rejection code")
        n -= sum(losses)
        if (n<0 or int(step["remaining"])!=n or int(step["step"])!=j
                or (j==len(steps))!=(not sum(losses))):
            raise ValueError("Inconsistent pruning step")
    if n!=int(r["added"]) or n!=int(r["within"])+int(r["between"]) or n!=int(r["calls"])-int(r["old_calls"]):
        raise ValueError("Unbalanced total")
    return len(steps)


def validate(label,r,reader,steps,keys=("proposals","occupied","multi")):
    if any(r[k]!=reader[k] for k in (*keys,"added","additions","membership","pair_hash")):
        raise ValueError("Different products")
    if not steps:
        if reader["checked"]!="NA":
            raise ValueError("Unpruned control marked compatible")
    elif (reader["checked"]!=r["added"] or int(reader["incompatible"])>int(reader["incidences"])
          or label!="path_only" and int(reader["incompatible"])):
        raise ValueError("Unverified topology")


def results():
    checks = keyed(records("R939_checks"),"rule","endpoint")
    audit = keyed(records("R938_audit"),"rule")
    scores = keyed(records("R938_scores"),"rule","endpoint")
    units = keyed(records("R938_units"),"rule","endpoint","unit")
    raw = records("R938_rounds")
    if {r["rule"] for r in raw}!=set(ORDER[2:]):
        raise ValueError("Incomplete history")
    steps = {label:trace(label,audit[label,],raw) for label in ORDER}
    return evaluate(ORDER,SEED,"vacant",audit,checks,scores,units,steps)


def evaluate(order,seed,primary,audit,checks,scores,units,lengths,keys=("proposals","occupied","multi")):
    prior = keyed(records("R668_scores",configuration=PHY,arm="recovery"),"endpoint")
    if (len(audit)!=len(order) or len(scores)!=3*len(order) or len(units)!=20*len(order)
            or set(checks)!=set(scores) or set(lengths)!=set(order)):
        raise ValueError("Incomplete proposal grid")
    samples = np.random.default_rng(seed).multinomial(18,np.full(18,1/18),N)
    original,unlabelled,detail,windows = {},{},[],[]
    for label in order:
        r = audit[label,]
        steps = lengths[label]
        for ep in QFO:
            reader = checks[label,ep]
            validate(label,r,reader,steps,keys)
            row = scores[label,ep]
            old = prior[ep,]
            last = int(row["unscored"])-int(row["added_unscored"])
            if not 0<=unlabelled.setdefault(ep,last)==last<=int(r["old_calls"]):
                raise ValueError("Inconsistent baseline coverage")
            result = balance(row,dict(old,unscored=last),r)
            ref = SimpleNamespace(name=ep,macro=ep!="VGNC")
            n = 18 if ep=="SwissTrees" else 1
            x,y = (by_unit(units,label,ep,prefix,n) for prefix in ("old_",""))
            if (not np.array_equal(original.setdefault(ep,x),x) or not np.array_equal(counts(old),x.sum(0))
                    or not np.array_equal(counts(row),y.sum(0)) or flatten(ref,x)!=values(old)
                    or result!=values(reader) or result!=flatten(ref,y) or row["added_scored_keys"]!=reader["scored"]):
                raise ValueError("Score discrepancy")
            for kind,z in projections(x,y):
                point = flatten(ref,z)
                delta = np.subtract(point,values(old))
                fields = dict(rule=label,kind=kind,endpoint=ep,**dict(zip(RATES,point)),
                              **dict(zip(("delta_"+k for k in RATES),delta)))
                gap = confirm(ep,x.tolist(),z.tolist(),fields)
                detail.append(dict(**fields,steps=steps,**{k:v for k,v in gap.items() if k!="delta_f1"}))
                if n>1:
                    draws = score(ep,np.stack([x,z],axis=1),None,samples)
                    windows.extend(interval(draws[:,1]-draws[:,0],delta,n,seed,rule=label,kind=kind,endpoint=ep))
    summary = list(panel(detail,order=order,primary=primary))
    return summary,detail,windows


def run():
    for key,data in zip(("panel","effects","paired"),results(),strict=True):
        table(HERE/("R940_"+key+".tsv"),data)


if __name__=="__main__":
    run()
