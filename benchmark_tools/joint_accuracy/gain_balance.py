"""Separate recovery and removal effects without rerunning or tuning a model."""
import argparse
from fractions import Fraction
from math import isclose
from statistics import mean

import numpy as np

from common import timed
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
import joint_gates as gates
from mixed_panel import KEYS,STAGES,lock
from report import table


CHANGES = ("added_tp","added_fp","lost_tp","removed_fp")
SPLITS = tuple(metric+"_"+kind for metric in ("p","r","f") for kind in CHANGES)
RATIOS = ("precision","recall","f1")
DELTAS = tuple("d_"+k for k in RATIOS)
EXTRA = ("d_gene_p","d_gene_r","d_gene_f1","d_coverage")


def ratios(t,f,m):
    if min(t,f,m)<0 or t+f==0 or t+m==0:
        raise ValueError("Empty denominator")
    return Fraction(t,t+f),Fraction(t,t+m),Fraction(2*t,2*t+f+m)


def changes(tp,fp,fn,added_tp,added_fp,lost_tp,removed_fp):
    """Decompose the exact endpoint differences using the final denominators."""
    p1 = ratios(tp,fp,fn)
    if (min(added_tp,added_fp,lost_tp,removed_fp)<0 or
            tp<added_tp or fp<added_fp or fn<lost_tp):
        raise ValueError("Inconsistent edit counts")
    initial = tp-added_tp+lost_tp,fp-added_fp+removed_fp,fn+added_tp-lost_tp
    p0 = ratios(*initial)
    den = tp+fp
    pos = tp+fn
    effects = {}
    for key,dt,df in zip(CHANGES,(added_tp,0,-lost_tp,0),(0,added_fp,0,-removed_fp),strict=True):
        effects["p_"+key] = ((1-p0[0])*dt-p0[0]*df)/den
        effects["r_"+key] = Fraction(dt,pos)
        effects["f_"+key] = ((2-p0[2])*dt-p0[2]*df)/(den+pos)
    for i,k in enumerate(("p","r","f")):
        if sum(effects[k+"_"+c] for c in CHANGES)!=p1[i]-p0[i]:
            raise ValueError("Disagreement between exact gains")
    return initial,p0,p1,effects


def decode(row):
    keys = ("tp","fp","fn",*CHANGES)
    counts = {k:int(row[k]) for k in keys}
    prior,before,after,effects = changes(**counts)
    for key,num in zip(keys[:3],prior,strict=True):
        if "prior_"+key in row and int(row["prior_"+key])!=num:
            raise ValueError("Different prior confusion counts")
    for key,a,b in zip(RATIOS,before,after,strict=True):
        if (float(row[key])!=float(b) or float(row["d_"+key])!=float(b)-float(a)
                or "prior_"+key in row and float(row["prior_"+key])!=float(a)):
            raise ValueError("Reported rates do not follow counts")
    gain = {k:float(v) for k,v in effects.items()}
    primary = {k:float(row[k]) for k in DELTAS}
    return {**counts,**gain,**primary,**{k:float(row[k]) for k in EXTRA if k in row}}


def summarize(rows,keys,views):
    """Macro effects are history means. Edit counts are observation totals."""
    if (len(set(keys))<2 or len(set(keys))!=len(keys) or not views or len(set(views))!=len(views)
            or len({r["mode"] for r in rows})!=1 or len({r["policy"] for r in rows})!=1):
        raise ValueError("Invalid comparison")
    data = {(r["key"],r["view"]):decode(r) for r in rows}
    if set(data)!={(k,v) for k in keys for v in views} or len(data)!=len(rows):
        raise ValueError("Partial or repeated history")
    metrics = (*DELTAS,*SPLITS,*(k for k in EXTRA if k in rows[0]))
    hist = np.array([[mean(data[k,v][m] for v in views) for m in metrics] for k in keys])
    if not np.isfinite(hist).all():
        raise ValueError("Missing delta")
    low,high = np.quantile(gates.weights(len(keys))@hist,[.025,.975],axis=0)
    ci = []
    average = {}
    for i,m in enumerate(metrics):
        vec = hist[:,i]
        omit = (vec.sum()-vec)/(len(keys)-1)
        average[m] = mean(vec)
        ci.append(dict(metric=m,histories=len(keys),delta=average[m],lower=low[i],upper=high[i],
                  positive=int(sum(vec>0)),negative=int(sum(vec<0)),min_loo=min(omit),max_loo=max(omit)))
    for m,k in zip(DELTAS,("p","r","f"),strict=True):
        if not isclose(average[m],sum(average[k+"_"+q] for q in CHANGES),abs_tol=1e-14,rel_tol=0.):
            raise ValueError("Unbalanced aggregate")
    total = {k:sum(r[k] for r in data.values()) for k in CHANGES}
    nadd = total["added_tp"]+total["added_fp"]
    ndrop = total["lost_tp"]+total["removed_fp"]
    return dict(histories=len(keys),views=len(views),**total,
        precision_of_additions=total["added_tp"]/nadd if nadd else None,
        false_fraction_removed=total["removed_fp"]/ndrop if ndrop else None,**average),ci


def run(dest,panel):
    root = base()
    study = panel in ("D","U")
    path = root/(lock.SELECTION if study else STAGES[panel]+"-review")
    inputs = sources([path])
    meta = verify(path)
    if not study and (meta["stage"]!=panel or tuple(meta["keys"])!=KEYS[panel]):
        raise ValueError("Unconfirmed panel")
    keys = getattr(lock.cases,panel) if study else KEYS[panel]
    views = ("stress",) if panel in ("U","T") else gates.VIEWS
    modes = lock.cases.MODES if study else tuple(r["mode"] for r in meta["decisions"])
    clock,table_data,bounds = {},[],[]
    with timed(clock,"readback"):
        history = list(tab(path/"histories.tsv"))
        intervals = list(tab(path/"intervals.tsv"))
        for m in modes:
            policy = lock.choice(root,m)["policy"]
            tag = dict(panel=panel,mode=m,policy=policy)
            current = [r for r in history if r["key"] in keys and r["mode"]==m and r["policy"]==policy]
            results,ci = summarize(current,keys,views)
            for row in ci[:3]:
                matches, = [r for r in intervals if r["mode"]==m and r["policy"]==policy
                            and r["metric"]==row["metric"] and r.get("panel",panel)==panel]
                for k in ("delta","lower","upper"):
                    if not isclose(float(matches[k]),row[k],abs_tol=1e-14,rel_tol=0.):
                        raise ValueError("Divergent interval calculation")
            table_data.append(dict(**tag,**results))
            bounds.extend(dict(**tag,**r) for r in ci)
    dest.mkdir()
    if sources([path])!=inputs:
        raise ValueError("Source drift")
    table(dest/"totals.tsv",table_data)
    table(dest/"effects.tsv",bounds)
    finish(dest,clock,inputs,code(__file__,gates,lock),panel=panel)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    p.add_argument("panel",choices=("D","U",*STAGES))
    a = p.parse_args()
    run(base()/a.output,a.panel)
