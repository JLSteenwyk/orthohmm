"""R942. Simultaneous omission of up to two fixed family weights per endpoint."""
from itertools import combinations
from math import prod

import numpy as np

import aggregate_stability as old
from common import HERE
from endpoint_tables import keyed, values
from matched_frontiers import ratio, score
from panel import ENDPOINTS as TESTS
from report import table
from validation_register import check, records


COEF = dict(zip(old.METRICS, ((1,1,1,1,1),(1,1,1,0,0),(3,1,1,1,3),(1,1,1,1,1)),strict=True))
COUNTS = (70,0,18,0,255)
TOTAL = {1:345344,2:13957030472}
PANELS = ("control","recovery")


def choices(n):
    return [()]+[(j,) for j in range(n)]+list(combinations(range(n),2))


def eval_axes(endpoint,counts,w,keep):
    axes = score(endpoint,counts,w,keep)
    if endpoint=="SwissTrees":
        n = keep.sum(axis=1)[:,None]
        axes = ratio(*(np.round(axes[...,i]*len(w)/n,8) for i in range(2)))
    return axes


def frames():
    source = keyed(records("R273b_points"),"panel","method","endpoint")
    totals = keyed(records("R493_methods"),"panel","configuration")
    names = sorted(k for a,k in totals if a=="recovery")
    old.controls(source,totals,names)
    raw,extra = (records("R"+tag+"_units") for tag in ("668","694b"))
    control = [len(names)+old.OURS.index(m) if m in old.OURS else j for j,m in enumerate(names)]
    cells = []
    for e,n in zip(TESTS,COUNTS,strict=True):
        original = np.array([[values(source[arm,m,e]) for m in names] for arm in old.ARMS.values()])
        options = choices(n)
        axes = np.empty((len(options),2,len(names),3))
        axes[0] = original
        if n:
            c,w = old.frame(e,raw,extra,names)
            if len(w)!=n:
                raise ValueError("Different reference size")
            for start in range(0,len(options),512):
                selected = options[start:start+512]
                keep = np.ones((len(selected),n))
                for j,subset in enumerate(selected):
                    keep[j,list(subset)] = 0
                outcomes = eval_axes(e,c,w,keep)
                checks = np.stack([outcomes[:,control],outcomes[:,:len(names)]],axis=1)
                if start==0:
                    if not np.allclose(checks[0],original,rtol=0,atol=1.e-11):
                        raise ValueError("Changed full panel")
                    checks[0] = original
                axes[start:start+len(selected)] = checks
        f1 = axes[:,:,:,2]
        better = f1[...,None,:] > f1[...,:,None]
        ties = f1[...,None,:] == f1[...,:,None]
        ranks = 1 + better.sum(-1) + (ties.sum(-1)-1)*.5
        if not np.all(ranks.sum(-1)==55) or not np.isfinite(axes).all():
            raise ValueError("Different rankings")
        cells.append((options,axes,ranks))
    return names,cells


def contrasts(names):
    for name in old.OURS:
        i = names.index(name)
        yield name,"control",i,0,i
        for j,method in enumerate(names):
            if method not in old.OURS:
                yield name,method,i,1,j


def dimensions(maximum):
    return [1+n+(n*(n-1)//2 if maximum==2 else 0) for n in COUNTS]


def scaled(parts,weights):
    """Convert *before* subtraction. Every binary64 value is an exact dyadic."""
    if len(parts)!=len(weights) or min(weights)<0 or not sum(weights):
        raise ValueError("Incorrect weights")
    exponent = 0
    for left,right in parts:
        if len(left)!=len(right) or not len(left):
            raise ValueError("Incomplete paired values")
        for x in left,right:
            if x.dtype!=np.float64 or np.any(x<0) or not np.isfinite(x).all():
                raise ValueError("Invalid measure")
            if np.any(x>0):
                exponent = max(exponent,53-int(np.frexp(x[x>0].min())[1]))
    # Bound every intermediate sum (including subtractions and negation)
    # before using int64. The endpoints are nonnegative, so each absolute
    # difference is bounded by the larger endpoint, not their sum.
    limit = 0
    for pair,w in zip(parts,weights,strict=True):
        x = max(float(y.max()) for y in pair)
        top,bottom = x.as_integer_ratio()
        limit += int(w)*((top<<exponent)//bottom)
        if limit>np.iinfo(np.int64).max or x>=2.**(63-exponent):
            raise OverflowError("Resolution outside checked summation range")
    out = []
    for (left,right),w in zip(parts,weights,strict=True):
        a,b = (np.ldexp(x,exponent) for x in (left,right))
        if not np.all(a==np.floor(a)) or not np.all(b==np.floor(b)):
            raise ValueError("Not exact")
        out.append(w*(a.astype(np.int64)-b.astype(np.int64)))
    return out,(1<<exponent)*sum(weights)


def signs(terms):
    """Smallest two variable axes form the query grid for the largest one."""
    if any(np.asarray(t).dtype!=np.int64 for t in terms):
        raise ValueError("Expected scaled int64 terms")
    total = prod(map(len,terms))
    if total>np.iinfo(np.int64).max:
        raise OverflowError("Combination count")
    constant = 0
    variable = []
    for t in terms:
        if len(t)==1:
            constant += int(t[0])
        else:
            variable.append(np.asarray(t))
    if len(variable)!=3:
        raise ValueError("Expected three omission axes")
    a,b,c = sorted(variable,key=len)
    t = -(a[:,None]+b[None,:]+constant).ravel()
    ordered = np.sort(c)
    less = int(np.searchsorted(ordered,t,side="left").sum(dtype=np.int64))
    atmost = int(np.searchsorted(ordered,t,side="right").sum(dtype=np.int64))
    return less,atmost-less,total-atmost


def witness(cells,terms,select):
    parts = []
    for e,(options,_,_),a in zip(TESTS,cells,terms,strict=True):
        drop = options[select(a)]
        if drop:
            parts.append(e+":"+"+".join(map(str,drop)))
    return ";".join(parts) or "none"


def effects(names,cells):
    previous = keyed(records("R695_changes"),"configuration","other","metric")
    for method,other,i,p,j in contrasts(names):
        for metric,weights in COEF.items():
            index = 2 if metric=="mean_rank" else 1
            arrays = [c[index] if index==2 else c[1][:,:,:,2] for c in cells]
            terms,scale = scaled([(x[:,1,i],x[:,p,j]) for x in arrays],weights)
            observed = sum(int(t[0]) for t in terms)/scale
            check(observed,previous[method,other,metric]["delta"],metric)
            for maximum in (1,2):
                reduced = [t[:n] for t,n in zip(terms,dimensions(maximum))]
                low,high = (sum(int(fn(x)) for x in reduced)/scale for fn in (np.min,np.max))
                neg,ties,pos = signs(reduced)
                if neg+ties+pos!=TOTAL[maximum] or not low<=observed<=high:
                    raise ValueError("Incomplete joint grid")
                better,worse = (neg,pos) if metric=="mean_rank" else (pos,neg)
                yield dict(configuration=method,other=other,metric=metric,at_most=maximum,
                           total=TOTAL[maximum],observed=observed,minimum=low,maximum=high,
                           better=better,tied=ties,worse=worse,
                           argmin=witness(cells,reduced,np.argmin),argmax=witness(cells,reduced,np.argmax))


def gates(names,cells):
    for method in old.OURS:
        i = names.index(method)
        for limit in (1,2):
            rows = []
            for (e,(_,x,_),n) in zip(TESTS,cells,dimensions(limit),strict=True):
                p,r,f = (x[:n,1,i,:]-x[:n,0,i,:]).T
                rows.append(dict(configuration=method,at_most=limit,endpoint=e,total=n,
                         precision_ok=int(sum(p>=0)),recall_ok=int(sum(r>=0)),f1_ok=int(sum(f>=0)),
                         p_f1_ok=int(sum((p>=0)&(f>=0))),p_r_f1_ok=int(sum((p>=0)&(r>=0)&(f>=0)))))
            yield from rows
            yield dict(configuration=method,at_most=limit,endpoint="joint",
                       **{k:prod(row[k] for row in rows) for k in rows[0] if k not in
                          ("configuration","at_most","endpoint")})


def run():
    names,cells = frames()
    table(HERE/"R942_contrasts.tsv",list(effects(names,cells)))
    table(HERE/"R942_protection.tsv",list(gates(names,cells)))


if __name__=="__main__":
    run()
