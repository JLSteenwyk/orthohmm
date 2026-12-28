"""Aggregate paired estimates across entire histories, not views or individual genes."""
from collections import defaultdict
from functools import lru_cache
from statistics import mean

import numpy as np

from witness_extract import VIEWS


RATIOS = ("precision","recall","f1")
DELTAS = tuple(prefix+"d_"+k for prefix in ("","shared_","founder_","other_") for k in RATIOS)


@lru_cache(maxsize=4)
def weights(n):
    if n<2:
        raise ValueError("Missing histories")
    ids = np.random.default_rng(814144).integers(0,n,(20000,n))
    result = np.stack([(ids==j).mean(axis=1) for j in range(n)],axis=1)
    result.flags.writeable = False
    return result


def paired(rows,keys,views=VIEWS):
    groups = defaultdict(list)
    for r in rows:
        groups[r["key"]].append(r)
    if (set(groups)!=set(keys) or len(rows)!=len(keys)*len(views) or
            any(sorted(r["view"] for r in group)!=sorted(views) for group in groups.values())):
        raise ValueError("Incomplete or repeated matched views")
    if len({r["mode"] for r in rows})!=1:
        raise ValueError("Never pool modes")
    values = np.array([[mean(row[k] for row in groups[key]) for k in DELTAS] for key in keys])
    if not np.isfinite(values).all():
        raise ValueError("Non-finite delta")
    draws = weights(len(keys))@values
    low,high = np.quantile(draws,[.025,.975],axis=0)
    return [dict(metric=k,histories=len(keys),positive=int(np.sum(v>0)),negative=int(np.sum(v<0)),
                 delta=mean(v),lower=a,upper=b) for k,v,a,b in zip(DELTAS,values.T,low,high)]


def summary(rows):
    return {k:mean(r[k] for r in rows) for k in (*RATIOS,*DELTAS)}


def screen(rows,keys,views=VIEWS):
    intervals = paired(rows,keys,views)
    detail = []
    out = summary(rows)
    for f in ("view","taxa","scale","clustered"):
        for value in sorted({r[f] for r in rows}):
            subset = [r for r in rows if r[f]==value]
            detail.append(dict(stratum=f,level=value,observations=len(subset),**summary(subset)))
    byview = [r for r in detail if r["stratum"]=="view"]
    for k in RATIOS:
        out["min_d_"+k] = min(r["d_"+k] for r in byview)
    for k in ("added_tp","added_fp","lost_tp","removed_fp","tp","fp","fn"):
        out[k] = int(sum(r[k] for r in rows))
    gain = out["added_tp"]+out["removed_fp"]-out["lost_tp"]-out["added_fp"]
    before = out["fp"]+out["fn"]+gain
    if before<=0:
        raise ValueError("No baseline errors")
    out["error_reduction"] = gain/before
    reasons = []
    for metric in ("precision","recall"):
        if out["d_"+metric]<=0:
            reasons.append("mean_"+metric)
    for metric in ("precision","f1"):
        if out["min_d_"+metric]<0:
            reasons.append("condition_"+metric)
    if not (out["d_f1"]>=.002 or (out["d_f1"]>0 and out["error_reduction"]>=.1)):
        reasons.append("effect")
    out["decision"] = "check_strata" if not reasons else "reject"
    out["reasons"] = ",".join(reasons) or "none"
    return out,detail,intervals
