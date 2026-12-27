"""R936. Separate measured copy exchanges from unconstrained opportunity limits."""
from statistics import mean
from types import SimpleNamespace

import numpy as np

from bridge_panel import anchor
from common import HERE
from endpoint_tables import keyed, values
from exchange_summary import interval, N
from matched_frontiers import score
from panel import aggregate, ENDPOINTS
from path_effects import SIZES
from report import table
from scores import flatten
from split_limit import RATES, QFO
from validation_register import check, movement, records, verify_counts


SEQ = "OrthoHMM2-Seq"
ARMS = ("exchange","split","both","one","connected")
LIMITS = ("pair_limit","all_limit")
DRAW = {"OrthoBench":61933,"SwissTrees":61934,"Three Kingdoms":61935}
FIELDS = ("tp","fp","fn")


def panel(arms):
    base,orig,earlier = (anchor(k) for k in ("R138","R002","historical"))
    current = aggregate(base)[SEQ]
    start = aggregate({**base,**orig})[SEQ]
    for name in ARMS+LIMITS:
        arm = arms[name]
        row = aggregate({**base,SEQ:arm})[SEQ]
        flags = {k+"_min_"+RATES[i]:min(arm[e][i]-p[SEQ][e][i] for e in ENDPOINTS)
                 for k,p in (("R138",base),("R002",orig),("historical",earlier)) for i in (0,2)}
        r = [arm[e][1]-base[SEQ][e][1] for e in ENDPOINTS]
        gains = [arm[e][1]-orig[SEQ][e][1]>=.02 for e in ENDPOINTS]
        recall = sum(gains)>=2 and any(gains[:3])
        effect = row["mean_F1"]-current["mean_F1"]
        no_loss = min(flags.values())>=0 and arm["Three Kingdoms"][0]==1
        passes = (no_loss and recall and min(r)>=0 and mean(r)>0 and effect>=.002
                  and row["mean_rank"]<start["mean_rank"])
        yield dict(rule=name,kind="observed" if name in ARMS else "ideal_limit",**row,**flags,
                   delta_mean=effect,delta_rank=row["mean_rank"]-current["mean_rank"],
                   delta_recall=mean(r),min_recall=min(r),recall_goal=int(recall),no_loss=int(no_loss),
                   thresholds=int(passes),eligible=int(passes and name=="exchange"))


def exposure(row,cov,audit):
    if any(audit[k]!=cov[k] for k in audit if k in cov):
        raise ValueError("Inconsistent graph coverage")
    kind = "cross_pairs" if row["endpoint"] in QFO else "all_pairs"
    for k in ("all_pairs","cross_pairs"):
        if int(cov[k])-int(cov["old_"+k])!=int(cov[k+"_added"])-int(cov[k+"_lost"]):
            raise ValueError("Inconsistent change in covered pairs")
    out = {}
    for action in ("added","lost"):
        marked = int(row["scored_"+action])
        missing = int(row["unscored_"+action])
        size = int(cov[kind+"_"+action])
        if min(marked,missing)<0 or marked+missing!=size:
            raise ValueError("Unaccounted exposures")
        out[action+"_assayed_fraction"] = marked/size if size else None
    return out


def units(ep,rows,source,control,output):
    n = SIZES[ep]
    w = np.array([float(r["weight"]) for r in rows])
    old,new = (np.array([[float(r[k+j]) for j in FIELDS] for r in rows]) for k in ("old_",""))
    if (len(rows)!=n or not np.all(w>0) or np.any((old[:,0]+old[:,2])!=(new[:,0]+new[:,2]))):
        raise ValueError("Invalid reference counts")
    for arr,row in ((old,control),(new,output)):
        if (np.any(arr<0) or np.any(arr*2%1!=0) or np.any(arr[:,::2]%1!=0)
                or (ep!="Three Kingdoms" and np.any(arr%1!=0))
                or not np.array_equal(arr.sum(axis=0),[int(row[k]) for k in FIELDS])):
            raise ValueError("Invalid family counts")
    if ep in DRAW:
        expected = np.array([[float(source[ep,str(i)][k]) for k in (*FIELDS,"weight")] for i in range(n)])
        if not np.array_equal(expected,np.column_stack((old,w))):
            raise ValueError("Different reference families")
    ref = SimpleNamespace(name=ep,macro=ep in ("SwissTrees","TreeFam-A"))
    if ep=="OrthoBench":
        ref.groups = {i:range(1+round(1/x)) for i,x in enumerate(w)}
        if any(1/(len(ref.groups[i])-1)!=x for i,x in enumerate(w)):
            raise ValueError("Invalid sizes")
    elif np.any(w!=1):
        raise ValueError("Unexpected weights")
    if flatten(ref,old)!=values(control) or flatten(ref,new)!=values(output):
        raise ValueError("Different rates")
    changes = movement(output)
    verify_counts(changes,control,output)
    for k,v in zip(RATES,np.subtract(values(output),values(control))):
        check(v,output["delta_"+k],k)
    if output["rule"] in LIMITS and (changes["lost_tp"] or changes["added_fp"]):
        raise ValueError("Not an optimistic limit")
    return old,new,w,changes


def bounds(axes):
    for name,x in axes.items():
        cap = axes["all_limit" if name in ("both","split","all_limit","pair_limit") else "pair_limit"]
        if np.any(x[:,0]>cap[:,0]) or np.any(x[:,1]<cap[:,1]):
            raise ValueError("Family exceeds theoretical limit")


def draws(ep,w,old,axes):
    n,seed = len(w),DRAW[ep]
    rng = np.random.default_rng(seed)
    matrix = np.stack([old]+[axes[k] for k in ARMS],axis=1)
    for start in range(0,N,500):
        sample = rng.multinomial(n,np.full(n,1/n),size=min(500,N-start))
        points = score(ep,matrix,w,sample)
        yield points[:,1:]-points[:,:1]


def effects():
    fixed = keyed(records("R668_scores",configuration=SEQ,arm="recovery"),"endpoint")
    prior = keyed(records("R668_units",configuration=SEQ),"endpoint","index")
    audit = keyed(records("R934_audit"),"rule","dataset")
    coverage = keyed(records("R935_coverage"),"rule","dataset")
    rows = keyed(records("R935_scores"),"rule","endpoint")
    raw = keyed(records("R935_units"),"rule","endpoint","index")
    if (len(fixed)!=5 or len(prior)!=343 or len(raw)!=7*sum(SIZES.values()) or len(rows)!=35
            or len(coverage)!=15 or set(coverage)!=set(audit)):
        raise ValueError("Incomplete panel")
    baseline = anchor("R138")[SEQ]
    points,windows,arms = [],[],{k:{} for k in ARMS+LIMITS}
    for ep in ENDPOINTS:
        before = fixed[ep,]
        if values(before)!=baseline[ep]:
            raise ValueError("Wrong arm")
        axes = {}
        for name in ARMS+LIMITS:
            row = rows[name,ep]
            if row["dataset"]!=before["dataset"]:
                raise ValueError("Different dataset")
            detail = [raw[name,ep,str(i)] for i in range(SIZES[ep])]
            old,axes[name],w,changes = units(ep,detail,prior,before,row)
            entry = name,row["dataset"]
            margins = exposure(row,coverage[entry],audit[entry]) if name in ARMS else {}
            result = arms[name][ep] = values(row)
            delta = np.subtract(result,baseline[ep])
            points.append(dict(rule=name,endpoint=ep,**dict(zip(RATES,result)),**changes,**margins,
                               **{"delta_"+k:x for k,x in zip(RATES,delta)},
                               marginal_precision=row["marginal_precision"],
                               precision_loss=int(delta[0]<0),recall_loss=int(delta[1]<0),f1_loss=int(delta[2]<0)))
        bounds(axes)
        if ep in DRAW:
            samples = np.concatenate(list(draws(ep,w,old,axes)))
            for j,name in enumerate(ARMS):
                delta = np.subtract(arms[name][ep],baseline[ep])
                windows.extend(interval(samples[:,j],delta,len(w),DRAW[ep],rule=name,endpoint=ep))
    return list(panel(arms)),points,windows


def run():
    for name,rows in zip(("panel","effects","paired"),effects(),strict=True):
        table(HERE/("R936_"+name+".tsv"),rows)


if __name__=="__main__":
    run()
