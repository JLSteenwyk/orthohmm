"""J033. Score changes, reach and uncertainty without interpreting unlabeled calls."""
import numpy as np

import empirical_metrics as metrics
from empirical_metrics import raw_score,scores
from verify_edits import compact


def direct(study,mode,folder):
    if mode not in ("seq","phy"):
        raise ValueError("Unknown prediction mode")
    groups = folder/"groups.txt"
    if study.qfo:
        if mode=="phy":
            observed,_ = study.qfo.score(folder/"pairs.tsv","native")
        else:
            observed,_ = study.qfo.score(groups,"named")
    else:
        data,_ = metrics.direct_groups.score(study.study,study.folder,study.manifest,
                        study.owners,groups,"named",True)
        observed = {raw_score.STUDIES[study.study]:data}
    return {key:dict(endpoint=key,units=len(data),counts_sha=raw_score.sufficient(data),
                     **raw_score.summary(key,data)) for key,data in observed.items()}


def check(before,after,changes):
    keep = changes["retained_tp"],changes["retained_fp"]
    if not (min(keep)>=0 and
            before["tp"]+before["fn"]==after["tp"]+after["fn"] and
            before["tp"]==keep[0]+changes["lost_tp"] and
            before["fp"]==keep[1]+changes["removed_fp"] and
            after["tp"]==keep[0]+changes["added_tp"] and
            after["fp"]==keep[1]+changes["added_fp"] and
            min(changes[k] for k in ("added_tp","lost_tp","added_fp","removed_fp"))>=0):
        raise ValueError("Scored changes do not reconcile")
    metrics.check_axes({k:after[k]-before[k] for k in metrics.RATES},
                       {k:changes["delta_"+k] for k in metrics.RATES})


def interval(endpoint,before,after,reps=20000):
    if endpoint=="YGOB":
        result = metrics.ygob.paired_bootstrap(dict(before=before,after=after),baseline="before",
                                                replicates=reps,seed=61125)
        data = result["comparisons"]["after"]
        return {k:[x/100. for x in data[k]["paired_95_percent_ci"]] for k in metrics.RATES}
    if endpoint!=before.ref.name or before.ref is not after.ref:
        raise ValueError("Different reference universes")
    values = scores.paired(before.ref,before,after,reps=reps,seed=61125)
    if values is None:
        if endpoint not in ("VGNC","TreeFam-A"):
            raise ValueError("Unexpected missing interval")
        return {}
    return {k:list(pair) for k,pair in zip(metrics.RATES,zip(*values),strict=True)}


def cross(first,second):
    n = len(first)
    if (not n or first.shape!=second.shape or any(v.min()<0 or v.max()>=n for v in (first,second))):
        raise ValueError("Indices outside partition")
    return compact(first.astype(np.int64)*n+second)


def pillar_changes(before,after,folder,names,old,new):
    """Intersect equivalence relations. An FP is retained only for the exact same pair."""
    keep = metrics.pillar_score(folder,names,cross(old,new))[0]["counts"]
    changes = {}
    for kind,negative in (("tp","lost_tp"),("fp","removed_fp")):
        changes["retained_"+kind] = int(keep[kind])
        changes["added_"+kind] = int(after["counts"][kind]-keep[kind])
        changes[negative] = int(before["counts"][kind]-keep[kind])
    changes.update({"delta_"+k:after["metrics"][k]-before["metrics"][k] for k in metrics.RATES})
    total = changes["added_tp"]+changes["added_fp"]
    changes["marginal_precision"] = changes["added_tp"]/total if total else None
    return changes


def within(scopes,eligible,x,y):
    return (scopes[x]==scopes[y])&eligible[scopes[x]]


def potential(before,scopes,eligible):
    ref = before.ref
    mask = ref.eligible&within(scopes,eligible,ref.x,ref.y)
    if ref.macro:
        fp = int((mask&before.pred&~ref.positive).sum())
    else:
        fp = sum(int(scopes[p[-2]]==scopes[p[-1]] and eligible[scopes[p[-2]]]) for p in before.fp)
    return dict(tp=int((before.tp&mask).sum()),fp=fp,fn=int((ref.positive&~before.tp&mask).sum()))


def pillar_potential(folder,names,previous,scopes,eligible):
    # A unique singleton for every gene outside the editable scopes.
    labels = compact(np.where(eligible[scopes],scopes,len(names)+np.arange(len(names))))
    all_inside = metrics.pillar_score(folder,names,labels)[0]["counts"]
    hits = metrics.pillar_score(folder,names,cross(previous,labels))[0]["counts"]
    return dict(tp=int(hits["tp"]),fp=int(hits["fp"]),fn=int(all_inside["tp"]-hits["tp"]))


def reach(before,possible,change):
    if (set(possible)!=set(metrics.RAW) or change["lost_tp"]>possible["tp"]
            or change["removed_fp"]>possible["fp"] or change["added_tp"]>possible["fn"]
            or any(not 0<=possible[k]<=before[k] for k in metrics.RAW)):
        raise ValueError("An edit outside the scoped reference")
    row = {}
    for k in metrics.RAW:
        row[k] = int(before[k])
        row["eligible_"+k] = possible[k]
        row["fraction_"+k] = possible[k]/before[k] if before[k] else "NA"
    return row


def report(key,prev,new,before,after,change,replicates=20000):
    check(prev,new,change)
    ci = interval(key,before,after,replicates)
    row = {k:v if v is not None else "NA" for k,v in change.items()}
    row["resamples"] = replicates if ci else 0
    for k in metrics.RATES:
        lo,hi = ci.get(k,("NA","NA"))
        if ci and not -1.<=lo<=hi<=1.:
            raise ValueError("Invalid paired interval")
        row[k+"_lower"],row[k+"_upper"] = lo,hi
    return row
