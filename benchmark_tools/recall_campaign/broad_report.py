"""R707: synchronous resampling over independent histories, never over nested tips."""
from collections import defaultdict,Counter
from itertools import product

import numpy as np
from common import HERE
from panel import rows
from report import table


SEEDS = tuple(range(73265301,73265309))
SIZES = (48,49,50,51)
MODES = ("seq","phy")
ARMS = ("control","recovery","of")
SCOPES = ("full","shared48")
MEASURES = ("precision","recall","f1","coverage","fpr","fnr","groups","singletons","fragmented",
            "merged","calls","tp","fp","fn","tn","attempt_recall","attempt_f1")
M = len(MEASURES)
COL = {k:i for i,k in enumerate(MEASURES)}
CHANGES = ("added_tp","lost_tp","added_fp","removed_fp","retained_tp","retained_fp")
DRAW = 20_000


def point(x):
    return float(x) if x!="NA" else np.nan


def data(scores):
    full = {}
    for r in scores:
        key = int(r["taxa"]),r["scope"],r["mode"],r["arm"],int(r["seed"])
        if key in full:
            raise ValueError("Repeated score")
        full[key] = r
        p = {k:point(r[k]) for k in MEASURES}
        if r["status"]=="complete":
            tp,fp,fn,tn = (p[k] for k in ("tp","fp","fn","tn"))
            expected = [tp/(tp+fp),tp/(tp+fn),2*tp/(2*tp+fp+fn),fp/(fp+tn),fn/(tp+fn)]
            if (not np.isfinite(list(p.values())).all() or
                    not np.allclose(expected,[p[k] for k in ("precision","recall","f1","fpr","fnr")],
                                    rtol=0,atol=1e-15) or p["calls"]!=tp+fp or
                    float(r["positives"])!=tp+fn or p["attempt_recall"]!=p["recall"] or p["attempt_f1"]!=p["f1"]):
                raise ValueError("Counts and performance disagree")
        elif (key[2]!="phy" or key[3]=="of" or r["status"] not in ("no_connected_markers","no_eligible_markers")
                or any(np.isfinite(p[m]) for m in MEASURES[:-2]) or p["attempt_recall"] or p["attempt_f1"]):
            raise ValueError("Invalid abstention")
    if set(full)!=set(product(SIZES,SCOPES,MODES,ARMS,SEEDS)):
        raise ValueError("Incomplete run ledger")
    for seed,mode,arm in product(SEEDS,MODES,ARMS):
        anchor = full[48,"full",mode,arm,seed]
        common = full[48,"shared48",mode,arm,seed]
        if any(anchor[k]!=common[k] for k in (*MEASURES,"status","pair_digest","genes","positives")):
            raise ValueError("Anchor changed on projection")
        for n in SIZES:
            a = full[n,"shared48",mode,arm,seed]
            b = full[n,"full",mode,arm,seed]
            if a["status"]!=b["status"] or any(a[k]!=anchor[k] for k in ("positives","genes")):
                raise ValueError("Reference universe changed")
    return full


def boundary(v):
    """Central increment minus the adjacent increments' mean, with no filling."""
    a,b,c,d = v
    return (c-b)-.5*((b-a)+(d-c))


def draws(seed=61129,n=DRAW):
    return np.random.default_rng(seed).multinomial(8,np.full(8,1/8),size=n)


def describe(w,x):
    valid = np.isfinite(x)
    support = int(valid.sum())
    if not support:
        return dict(n=0,mean=None,low=None,high=None,valid_draws=0,negative=None,positive=None,
                    minimum=None,maximum=None)
    x = x[valid]
    mass = w[:,valid]
    den = mass.sum(axis=1)
    boot = (mass*x).sum(axis=1)
    use = den>0
    lo,hi = np.quantile(boot[use]/den[use],[.025,.975])
    return dict(n=support,mean=x.mean(),low=lo,high=hi,valid_draws=int(use.sum()),
             negative=int((x<0).sum()),positive=int((x>0).sum()),minimum=x.min(),maximum=x.max())


def summarize(w,values,tag,fields):
    if values.shape!=(8,len(fields)):
        raise ValueError("Wrong number of histories")
    for k,x in zip(fields,values.T,strict=True):
        stats = describe(w,x)
        yield dict(**tag,measure=k,**stats,below_guard=(
            int((x<-.005).sum()) if k in ("f1","attempt_f1") and tag["contrast"]!="level" else None))


def comparisons(scores,w):
    for scope,mode in product(SCOPES,MODES):
        matrix = {}
        for arm in ARMS:
            matrix[arm] = np.array([[[point(scores[n,scope,mode,arm,s][k]) for k in MEASURES]
                             for s in SEEDS] for n in SIZES])
        for label,engine in (("level","control"),("level","recovery"),("level","of"),
                              ("vs_control","recovery"),("vs_of","recovery")):
            test = matrix[engine]
            if label!="level":
                test = test-matrix[label.removeprefix("vs_")]
            for i,n in enumerate(SIZES):
                tag = dict(mode=mode,scope=scope,arm=engine,taxa=n,contrast=label)
                yield from summarize(w,test[i],tag,MEASURES)
                if i and scope=="shared48":
                    yield from summarize(w,test[i]-test[i-1],dict(tag,contrast="step_"+label),MEASURES)
            if scope=="shared48":
                tag = dict(mode=mode,scope=scope,arm=engine,taxa=50,contrast="boundary_"+label)
                yield from summarize(w,boundary(test),tag,MEASURES)


def expected_changes(scores):
    for n,scope,mode,seed in product(SIZES,SCOPES,MODES,SEEDS):
        pairs = [("vs_"+a,(n,a),(n,"recovery")) for a in ("control","of")]
        if n>48 and scope=="shared48":
            pairs.extend(("step_"+a,(n-1,a),(n,a)) for a in ARMS)
        for name,(i,u),(j,v) in pairs:
            a,b = (scores[x,scope,mode,y,seed] for x,y in ((i,u),(j,v)))
            if a["status"]==b["status"]=="complete":
                yield (n,scope,mode,seed,name),a,b


def changes(scores,source,w):
    groups,found = defaultdict(lambda:np.full((8,len(CHANGES)),np.nan)),{}
    for r in source:
        k = (int(r["taxa"]),r["scope"],r["mode"],int(r["seed"]),r["contrast"])
        if k in found:
            raise ValueError("Repeated difference")
        found[k] = r
    for k,a,b in expected_changes(scores):
        n,scope,mode,seed,name = k
        row = found.pop(k)
        for field,lost in (("tp","lost_tp"),("fp","removed_fp")):
            keep = int(row["retained_"+field])
            if keep+int(row[lost])!=int(a[field]) or keep+int(row["added_"+field])!=int(b[field]):
                raise ValueError("Counts differ")
        groups[n,scope,mode,name][SEEDS.index(seed)] = [int(row[key]) for key in CHANGES]
    if found:
        raise ValueError("Unexpected difference")
    for (n,scope,mode,name),v in sorted(groups.items()):
        yield from summarize(w,v,dict(mode=mode,scope=scope,taxa=n,contrast=name),CHANGES)


def support(raw,events,changes_,scores,w):
    by = defaultdict(Counter)
    trace,check,truth = Counter(),Counter(),Counter()
    for r in raw:
        key = int(r["taxa"]),r["scope"],int(r["seed"])
        n,scope,seed = key
        before,after = r["before"],r["after"]
        if int(r["unlabelled"]) or int(r["tp"])+int(r["fp"])!=int(r["predicted"]):
            raise ValueError("Incomplete labels")
        for arm,tag in (("control",before),("recovery",after)):
            if tag!="none":
                for k in ("tp","fp"):
                    truth[key,arm,k] += int(r[k])
        if "none" not in (before,after):
            continue
        kind = "added" if before=="none" else "removed"
        label = after if kind=="added" else before
        family = label if label.startswith("hmm_") else "same_source"
        direct = int(r["directions"])
        for k in ("tp","fp"):
            count = int(r[k])
            trace[key,kind,family,k] += count
            for typ in (label,"all"):
                dest = by[n,scope,kind,typ,seed]
                dest[k] += count
                dest["d"+str(direct)] += count
    for r in events:
        key = int(r["taxa"]),r["scope"],int(r["seed"])
        for k in ("tp","fp"):
            check[key,r["event"],r["channel"],k] += int(r[k])
    if trace!=check:
        raise ValueError("Origin check failed")
    for n,scope,seed,arm,k in product(SIZES,SCOPES,SEEDS,("control","recovery"),("tp","fp")):
        s = scores[n,scope,"phy",arm,seed]
        if truth[(n,scope,seed),arm,k]!=(int(s[k]) if s["status"]=="complete" else 0):
            raise ValueError("Changed native prediction")
    for r in changes_:
        if r["mode"]=="phy" and r["contrast"]=="vs_control":
            for kind,k in product(("added","removed"),("tp","fp")):
                dest = by[int(r["taxa"]),r["scope"],kind,"all",int(r["seed"])]
                col = "lost" if (kind,k)==("removed","tp") else kind
                if dest[k]!=int(r[col+"_"+k]):
                    raise ValueError("Evidence mismatch")
    for n,scope,kind,label in product(SIZES,SCOPES,("added","removed"),
            ("all","native_high","native_medium","hmm_complement","hmm_island")):
        valid = np.array([scores[n,scope,"phy","recovery",s]["status"]=="complete" for s in SEEDS])
        c = [by[n,scope,kind,label,s] for s in SEEDS]
        tp,fp,*directions = [np.array([r[k] for r in c]) for k in ("tp","fp","d0","d1","d2")]
        if (tp+fp!=sum(directions)).any() or np.any((tp+fp)[~valid]):
            raise ValueError("Missing evidence")
        total = tp+fp
        ppv = np.divide(tp,total,out=np.full(8,np.nan),where=total>0)
        stats = describe(w,ppv)
        pooled = tp.sum()/total.sum() if total.sum() else None
        yield dict(taxa=n,scope=scope,event=kind,source=label,complete=int(valid.sum()),
                   tp=tp.sum(),fp=fp.sum(),calls=total.sum(),pooled_positive_fraction=pooled,
                   **{f"primary_{j}":z.sum() for j,z in enumerate(directions)},**stats)


def run():
    w = draws()
    metrics = data(rows(HERE/"R706_scores.tsv"))
    paired = list(rows(HERE/"R706_changes.tsv"))
    transition = list(changes(metrics,paired,w))
    evidence = list(support(rows(HERE/"R706_support.tsv"),rows(HERE/"R706_origins.tsv"),paired,metrics,w))
    table(HERE/"R707_effects.tsv",list(comparisons(metrics,w)))
    table(HERE/"R707_changes.tsv",transition)
    table(HERE/"R707_support.tsv",evidence)


if __name__=="__main__":
    run()
