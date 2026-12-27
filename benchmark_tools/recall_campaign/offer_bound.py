"""R633. Rational dual upper bounds for any disjoint choice of offer bundles.

The LP finds prices, not a proposed set of calls. Only inequalities rechecked
over the rationals can lead to a reported bound.
"""
from fractions import Fraction as F
from math import ceil
import os
import sys
from typing import NamedTuple
import warnings

import numpy as np
from scipy.optimize import linprog, OptimizeWarning
from scipy.sparse import coo_matrix

from common import REC,HERE,digest,read,timed,write
import offer_counts as a
from panel import rows
from report import table

SCALE = 10**10
POOLS = dict(anchors=a.LAYERS[:3],trees=a.LAYERS[3:],combined=a.LAYERS)


class Objective(NamedTuple):
    numerator: F
    denominator: F
    room: F
    terms: tuple  # left, right, incremental numerator, denominator, cost


def model(base,gains,measure,slack=F(0)):
    t,f,n = base
    if not (t>0 and f>=0 and n>=t and 0<=slack<t/(t+f)):
        raise ValueError("Invalid control")
    floor = t/(t+f)-slack
    k = (1-floor)/floor
    if measure=="f1":
        return Objective(2*t,t+f+n,k*t-f,tuple(
            (u,v,2*x,x+y,y-k*x) for u,v,x,y in gains))
    if measure=="precision":
        return Objective(t,t+f,F(0),tuple((u,v,x,x+y,F(0)) for u,v,x,y in gains))
    if measure=="recall":
        return Objective(t,n,F(0),tuple((u,v,x,F(0),F(0)) for u,v,x,_ in gains))
    raise ValueError("Unknown ratio")


def suggest(prob):
    """Minimize an upper bound directly, with a nonnegative price per vertex."""
    loc = {v:i+2 for i,v in enumerate(sorted({k for e in prob.terms for k in e[:2]}))}
    i,j,w = [0,0],[0,1],[float(prob.denominator),-float(prob.room)]
    target = [float(prob.numerator)]
    for pos in loc.values():
        i.append(0)
        j.append(pos)
        w.append(-1.)
    for row,(u,v,n,d,c) in enumerate(prob.terms,1):
        target.append(float(n))
        for col,val in ((0,d),(1,c),(loc[u],1),(loc[v],int(u!=v))):
            if val:
                i.append(row)
                j.append(col)
                w.append(float(val))
    matrix = coo_matrix((w,(i,j)),shape=(len(target),len(loc)+2)).tocsr()
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="Unrecognized options detected.*threads",category=OptimizeWarning)
        fit = linprog(np.r_[1.,np.zeros(len(loc)+1)],A_ub=-matrix,b_ub=-np.array(target),
                      bounds=(0,None),method="highs",options={"threads":1})
    if not fit.success or not np.all(np.isfinite(fit.x)):
        raise ValueError(fit.message)
    b,lam,*prices = [max(0,ceil(float(x)*SCALE)) for x in fit.x]
    y = {v:prices[col-2] for v,col in loc.items()}
    for u,v,n,d,c in prob.terms:
        deficit = n*SCALE - (b*d+lam*c+y[u]+(y[v] if u!=v else 0))
        y[u] += max(0,ceil(deficit))
    b = max(b,ceil((prob.numerator*SCALE+sum(y.values())+lam*prob.room)/prob.denominator))
    return dict(b=b,lam=lam,prices=[[v,x] for v,x in sorted(y.items()) if x])


def verify(prob,ticket):
    b,lam,listed = (ticket[k] for k in ("b","lam","prices"))
    prices = dict(listed)
    if (len(prices)!=len(listed) or any(type(x) is not int or x<0
            for x in (b,lam,*prices,*prices.values()))):
        raise ValueError("Unverified price")
    if prob.denominator*b < SCALE*prob.numerator+sum(prices.values())+lam*prob.room:
        raise ValueError("Insufficient credit")
    for u,v,n,d,c in prob.terms:
        fee = prices.get(u,0)+(prices.get(v,0) if v!=u else 0)
        if n*SCALE > b*d+lam*c+fee:
            raise ValueError("Underpriced bundle")
    return F(b,SCALE)


def inputs(where,ep,layers,family=None):
    control = None
    options,vertices = [],set()
    for layer in layers:
        with np.load(where/f"{layer}_{ep}.npz") as z:
            before,den,u,v,i,k,tp,fp = (z[key] for key in ("before","den","u","v","i","k","tp","fp"))
        if control is None:
            control = before,den
        elif not np.array_equal(before,control[0]) or not np.array_equal(den,control[1]):
            raise ValueError("Changing control across layers")
        if (np.any(den<=0) or np.any(u>v) or np.any(i<0) or np.any(i>=len(u))
                or np.any(k<0) or np.any(k>=len(den)) or np.any(before<0)
                or np.any(tp<0) or np.any(fp<0)):
            raise ValueError("Invalid evidence")
        use = np.arange(len(k)) if family is None else np.flatnonzero(k==family)
        identity = {}
        for j in use:
            x,y = identity.setdefault(int(i[j]),(F(0),F(0)))
            scale = int(den[k[j]])
            identity[int(i[j])] = (x+F(int(tp[j]),scale),y+F(int(fp[j]),scale))
        for code,(x,y) in identity.items():
            # Deleting an FP-only choice from a disjoint matching can
            # never lower the objective or violate the precision floor.
            if x>0:
                left,right = int(u[code]),int(v[code])
                options.append((left,right,x,y))
                vertices.update([left,right])
    before,den = control
    if ep=="TreeFam-A" and len(before)!=1:
        raise ValueError("Expected the pooled TreeFam-A reference")
    if family is not None:
        before,den = before[[family]],den[[family]]
    tp,fp,fn = [sum(F(int(v),int(d)) for v,d in zip(col,den,strict=True)) for col in before.T]
    if ep in {"TreeFam-A","SwissTrees"}:
        tp,fp,fn = tp+2,fp+2,fn+2
    return (tp,fp,tp+fn),options,len(vertices)


def estimate(where,ep,layers,tickets=None):
    result = {}
    def upper(label,prob):
        t = suggest(prob) if tickets is None else tickets[label]
        result[label] = t
        return verify(prob,t)
    base,options,n = inputs(where,ep,layers)
    if ep=="SwissTrees":
        with np.load(where/f"{layers[0]}_{ep}.npz") as z:
            size = len(z["before"])
        axes = []
        for measure in ("precision","recall"):
            total = F(0)
            for k in range(size):
                start,choices,_ = inputs(where,ep,layers,k)
                total += min(1,upper(f"{k}_{measure}",model(start,choices,measure)))
            axes.append(min(1,total/size+F(1,10**8)))
        x,y = axes
        bound = 2*x*y/(x+y)+F(1,10**12)
    else:
        # Roundoff slack is well beyond the float error for these small
        # sums. TF's reported 8-decimal axes also permit a precision tie.
        slack = F(11,10**9) if ep=="TreeFam-A" else F(1,10**12)
        bound = upper("f1",model(base,options,"f1",slack))
        bound += F(3,10**8) if ep=="TreeFam-A" else F(1,10**12)
    if tickets is not None and tickets!=result:
        raise ValueError("Unrecognized proof")
    out = dict(endpoint=ep,beneficial=len(options),vertices=n,
            checks=len(result),priced=sum(len(t["prices"]) for t in result.values()),
            upper_f1=ceil(min(1,bound)*SCALE)/SCALE)
    return out,result


def source(ds):
    path,receipt = a.p.s.prior("R632",ds)
    if read(path/"verified.json")["code"]!=digest(a.__file__):
        raise ValueError("Changed marginal cost definition")
    roster = list(rows(path/"events.tsv"))
    names = list(dict.fromkeys(r["endpoint"] for r in roster))
    if (len(roster)!=len(names)*len(a.LAYERS) or
            sum(int(r["replayed"]) for r in roster)!=144*len(names)):
        raise ValueError("Incomplete panel")
    return path,receipt,names


def run(ds,dest):
    clock,output = {},[]
    dest.mkdir()
    with timed(clock,"read"):
        path,receipt,names = source(ds)
        expected = {r["endpoint"]:float(r["f1"]) for r in rows(HERE/"R135_scores.tsv") if r["mode"]=="phy"}
    for ep in names:
        for scope,layers in POOLS.items():
            with timed(clock,ep+"_"+scope):
                result,proof = estimate(path,ep,layers)
                if not (expected[ep]<=result["upper_f1"]<=1):
                    raise ValueError("Below control")
                write(dest/f"{ep}_{scope}.json",proof)
                output.append(dict(scope=scope,**result,control=expected[ep],
                                   max_delta=result["upper_f1"]-expected[ep]))
    table(dest/"bounds.tsv",output)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),clock=clock,events=receipt,
          files={k.name:digest(k) for k in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
