"""R639. A fractional relaxation for retaining entire components, not a classifier."""
from collections import defaultdict
from fractions import Fraction as F
from math import ceil
import os
import sys

import numpy as np
from common import REC,digest,read,timed,write
import component_cost as cost
from panel import rows
from report import table


def fractional(base,offers,alpha,threshold):
    """Maximize alpha*(TP+gains)/(D+new_weight) subject to precision."""
    t,f,d = base
    offers = list(offers)
    if (not t>0 or f<0 or d<t+f or not 0<=threshold<=t/(t+f)
            or any(x<0 or y<0 for x,y in offers)):
        raise ValueError("Invalid costs")
    # Feasible prefix lengths are contiguous. The ratio is monotone
    # within each segment; only the terminal segment may be partial.
    tp,weight = t,F(0)
    best = alpha*t/d
    lam = F(0)
    for ratio,x,w in sorted(((x/(x+y),x,x+y) for x,y in offers if x),reverse=True):
        room = tp-threshold*(t+f+weight)
        if room<0:
            raise ValueError("Infeasible prefix")
        if tp+x<threshold*(t+f+weight+w):
            share = room/(threshold*w-x)
            best = max(best,alpha*(tp+share*x)/(d+weight+share*w))
            lam = max(F(0),(alpha*ratio-best)/(threshold-ratio))
            break
        tp += x
        weight += w
        best = max(best,alpha*tp/(d+weight))
    check(base,offers,alpha,threshold,best,lam)
    return best


def check(base,offers,alpha,threshold,upper,lam):
    """A nonnegative price proves an upper bound in any ordering."""
    t,f,d = base
    fee = upper*d-alpha*t-lam*(t-threshold*(t+f))
    for x,y in offers:
        fee -= max(F(0),alpha*x-upper*(x+y)+lam*(x-threshold*(x+y)))
    # Prices certify <=; equality certifies the prefix relaxation is sharp.
    if fee!=0 or lam<0:
        raise ValueError("Bound not certified")


def summarize(ep,b):
    macro = ep=="SwissTrees"
    tf = ep=="TreeFam-A"
    n = len(b["den"]) if macro else 1
    initial = [[F(0),F(0),F(0)] for _ in range(n)]
    for i,unit in enumerate(b["before"]):
        for j,value in enumerate(unit):
            initial[i if macro else 0][j] += F(int(value),int(b["den"][i]))
    if tf or macro:
        if tf and len(b["before"])!=1:
            raise ValueError("Not one pooled reference")
        initial = [[t+2,f+2,fn+2] for t,f,fn in initial]
    out = []
    for subset in ("limited","all"):
        scores = [defaultdict(lambda:[F(0),F(0)]) for _ in range(n)]
        for i,k,x,y,small in zip(*(b[key] for key in ("i","k","tp","fp","limited")),strict=True):
            if subset=="limited" and not small:
                continue
            pending = scores[k if macro else 0][int(i)]
            pending[0] += F(int(x),int(b["den"][k]))
            pending[1] += F(int(y),int(b["den"][k]))
        if macro:
            # Different choices per axis and family, deliberately optimistic.
            p,r = F(0),F(0)
            for (t,f,fn),choices in zip(initial,scores,strict=True):
                p += fractional((t,f,t+f),choices.values(),1,F(0))
                r += (t+sum(x for x,y in choices.values()))/(t+fn)
            p,r = (min(F(1),v/n+F(1,10**8)) for v in (p,r))
            safe = free = 2*p*r/(p+r)+F(1,10**12)
        else:
            (t,f,fn), = initial
            options = list(scores[0].values())
            slack = F(11,10**9) if tf else F(1,10**12)
            correction = F(3,10**8) if tf else F(1,10**12)
            base = t,f,2*t+f+fn
            free = fractional(base,options,2,F(0))+correction
            safe = fractional(base,options,2,t/(t+f)-slack)+correction
        if free<safe:
            raise ValueError("Not monotone")
        safe,free = (ceil(min(1,x)*10**10)/10**10 for x in (safe,free))
        out.append(dict(scope=subset,guarded=safe,unrestricted=free))
    return out


def run(ds,dest):
    clock,bounds = {},[]
    dest.mkdir()
    with timed(clock,"read"):
        matched,scores = cost.m.c.t.s.prior("R637",ds)
        folder,charges = cost.m.c.t.s.prior("R638",ds)
        if (read(folder/"verified.json")["code"]!=digest(cost.__file__)
                or read(folder/"verified.json")["sources"]!=read(matched/"verified.json")["sources"]):
            raise ValueError("Changed decision problem")
        target = {(z["experiment"].removesuffix("-open"),z["endpoint"]):z
                  for z in rows(matched/"scores.tsv") if z["experiment"].endswith("-open")}
        info = {(z["rule"],z["endpoint"],z["scope"]):z for z in rows(folder/"costs.tsv")}
        if len(target)!=39*(3 if ds=="qfo" else 1) or len(info)!=2*len(target):
            raise ValueError("Missing problem")
    with timed(clock,"bounds"):
        for (rule,ep),before in target.items():
            previous = info[rule,ep,"limited"]
            if any(float(previous[k])!=float(before[k]) for k in
                   ("tp","fp","fn","precision","recall","f1")):
                raise ValueError("Incomplete charge reconstruction")
            with np.load(folder/f"{rule}_{ep}.npz") as buf:
                work = summarize(ep,dict(buf))
            for result in work:
                x = info[rule,ep,result["scope"]]
                if (float(x["f1"])>result["unrestricted"] or
                        result["unrestricted"]>float(x["ideal_f1"])+1e-7):
                    raise ValueError("Inconsistent bounds")
                bounds.append(dict(rule=rule,endpoint=ep,**result,ideal=x["ideal_f1"],
                                   accept_all=x["f1"]))
    table(dest/"bounds.tsv",bounds)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],
        inputs=dict(charges=charges,scores=scores),clock=clock,code=digest(__file__),
        files={"bounds.tsv":digest(dest/"bounds.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
