"""R817. Contrast recovery and copy splitting. No selection or prediction."""
from itertools import product

import numpy as np

from common import HERE
from copy_factorial import CELLS, ENDPOINTS, METRICS, contrasts
from endpoint_tables import keyed, values
from matched_frontiers import ratio, score
from report import table
from validation_register import records, check

STAGES = ("base","root","join","full")
CHANGES = (("base","root"), ("base","join"), ("base","full"), ("root","full"), ("join","full"))
SEED = 61811


def any_array(x):
    return np.array([float(x[f]) for f in METRICS])


def terms(x, cells):
    for p in cells:
        a,b,c,d = (x[p,k] for k in STAGES)
        root = ((b-a)+(d-c))/2
        join = ((c-a)+(d-b))/2
        if not np.allclose(root+join,d-a,atol=1.e-14,rtol=0):
            raise ValueError("Effects do not add")
        for k,v in (("root",root),("join",join),("root_by_join",d-b-c+a),("recovery",d-a)):
            yield ("within",p,k), v
    # Sum and product interactions on the score scale, not independent trials.
    for stage in (*STAGES,"recovery","added_joins"):
        if stage in STAGES:
            delta = {p:x[p,stage] for p in cells}
        else:
            before = "base" if stage=="recovery" else "root"
            delta = {p:x[p,"full"]-x[p,before] for p in cells}
        for factor,v in contrasts(delta):
            yield ("across",stage,factor), v


def verify_transition(r, a, b):
    for field,held,plus,minus in (("tp","retained_tp","added_tp","lost_tp"),
                                  ("fp","retained_fp","added_fp","removed_fp")):
        if (int(a[field])!=int(r[held])+int(r[minus])
                or int(b[field])!=int(r[held])+int(r[plus])
                or min(int(r[k]) for k in (held,plus,minus))<0):
            raise ValueError("Incorrect retained/changed counts")
    n = int(r["added_tp"])+int(r["added_fp"])
    if n:
        check(r["marginal_precision"],int(r["added_tp"])/n,"PPV")
    elif r["marginal_precision"]!="NA":
        raise ValueError("Undefined PPV")
    for k in METRICS:
        check(r["delta_"+k],float(b[k])-float(a[k]),k)


def verify_overlap(row, old, new):
    n,a,b,c,d = (int(row[k]) for k in (
        "original_joins","original_in_base","original_in_root","original_in_extra","original_in_full"))
    if (min(n,a,b,c,d)<0 or n!=old or int(row["new_joins"])!=new
            or b+c!=d or max(a+c,d)>n or c>new):
        raise ValueError("Overlapping or lost join evidence")
    if row["policy"]=="observed" and (a or b or c!=n or n!=new):
        raise ValueError("Incorrect control joins")


def verify_cells(x, cells, audit, changes, overlap, reference):
    by = keyed(changes,"policy","endpoint","prior","stage")
    flow = keyed(overlap,"policy","endpoint","label")
    source = keyed(reference,"policy","endpoint","layer")
    raw = keyed(audit,"policy","stage")
    if (len(x)!=12*len(cells) or len(flow)!=7*len(cells) or len(raw)!=4*len(cells)
            or len(by)!=27*len(cells)):
        raise ValueError("Expected complete observations")
    for p in cells:
        n = {k:int(raw[p,k]["pairs"]) for k in STAGES}
        if n["join"]-n["base"]!=n["full"]-n["root"]:
            raise ValueError("Inconsistent additions")
        old = int(raw["observed","full"]["pairs"])-int(raw["observed","root"]["pairs"])
        verify_overlap(flow[p,"all","unrestricted"],old,n["full"]-n["root"])
        for ep in ENDPOINTS:
            base = source[p,ep,"delivered"]
            for k in (*METRICS,"tp","fp","fn"):
                check(x[p,ep,"base"][k],base[k],k)
            for k in STAGES:
                z = x[p,ep,k]
                values(z)
                counts = [int(z[i]) for i in ("positive_keys","negative_keys","unscored")]
                if (sum(counts)!=n[k] or min(counts)<0 or counts[0]>int(z["tp"]) or counts[1]>int(z["fp"])
                        or int(z["tp"])+int(z["fn"])!=int(base["tp"])+int(base["fn"])):
                    raise ValueError("Call denominator mismatch")
                verify_transition(by[p,ep,"observed_"+k,k],x["observed",ep,k],z)
            for a,b in CHANGES:
                verify_transition(by[p,ep,a,b],x[p,ep,a],x[p,ep,b])
            root = by[p,ep,"root","full"]
            plain = by[p,ep,"base","join"]
            for label,key in (("positive","added_tp"),("negative","added_fp")):
                if (root[key]!=plain[key] or any(int(z[j]) for z in (root,plain)
                                                  for j in ("lost_tp","removed_fp"))):
                    raise ValueError("Joins altered existing pair decisions")
                verify_overlap(flow[p,ep,label],int(by["observed",ep,"root","full"][key]),int(root[key]))


def swiss(x, cells, units, draws):
    n = 18
    axes = list(product(cells,STAGES))
    known = keyed(units,"policy","stage","unit")
    if len(known)!=n*len(axes):
        raise ValueError("Missing SwissTrees units")
    data = np.array([[[int(known[p,k,str(i)][j]) for j in ("tp","fp","fn")]
                      for p,k in axes] for i in range(n)])
    if np.any(data<0) or np.ptp(data[:,:,0]+data[:,:,2],axis=1).any():
        raise ValueError("Different SwissTrees labels")
    point = score("SwissTrees",data,None,np.ones((1,n)))[0]
    canon = ratio(np.round(point[:,0],8),np.round(point[:,1],8))
    for (p,k),sums,at in zip(axes,data.sum(axis=0),canon,strict=True):
        saved = x[p,"SwissTrees",k]
        for name,value in zip((*METRICS,"tp","fp","fn"),(*at,*sums),strict=True):
            check(saved[name],value,name)
    weights = np.random.default_rng(SEED).multinomial(n,np.full(n,1/n),size=draws)
    samples = score("SwissTrees",data,None,weights)
    table = dict(zip(axes,np.moveaxis(samples,1,0),strict=True))
    for name,vals in terms(table,cells):
        lower,upper = np.quantile(vals,[.025,.975],axis=0)
        for metric,a,b in zip(METRICS,lower,upper,strict=True):
            yield (*name,metric),dict(units=n,draws=draws,seed=SEED,low=a,high=b)


def effects(x, cells, units, draws=20000):
    bounds = dict(swiss(x,cells,units,draws))
    for ep in ENDPOINTS:
        data = {(p,k):any_array(x[p,ep,k]) for p,k in product(cells,STAGES)}
        for (scope,key,factor),v in terms(data,cells):
            for metric,delta in zip(METRICS,v,strict=True):
                interval = bounds.pop((scope,key,factor,metric)) if ep=="SwissTrees" else {}
                yield dict(endpoint=ep,scope=scope,context=key,contrast=factor,metric=metric,delta=delta,**interval)
    if bounds:
        raise ValueError("Extra intervals")


def run():
    x = keyed(records("R816_scores"),"policy","endpoint","stage")
    cells = tuple(p for p in CELLS if (p,"VGNC","base") in x)
    if "observed" not in cells:
        raise ValueError("Missing anchor")
    verify_cells(x,cells,records("R816_audit"),records("R816_changes"),records("R816_overlap"),
                 records("R800_scores"))
    result = list(effects(x,cells,records("R816_units")))
    table(HERE/"R817_effects.tsv",result)
