"""R634. Recheck stored upper certificates in integers; no LP calls."""
from collections import defaultdict
from fractions import Fraction as F
from math import lcm,ceil
import os
import sys

import numpy as np
from common import REC,HERE,digest,timed,write,read
from panel import rows,ENDPOINTS
from relay_capacity import prior
from report import table

UNIT = 10**10
LEFT = ("base","iter","stable")
RIGHT = ("global","parents","parsimony","twice")


def raw(path,layers,ep):
    base = None
    summaries = []
    for layer in layers:
        with np.load(path/f"{layer}_{ep}.npz") as o:
            weights,o_base = o["den"].tolist(),o["before"].tolist()
            if base is None:
                base = weights,o_base
            if base!=(weights,o_base) or any(d<=0 for d in weights):
                raise ValueError("Incompatible controls")
            vertices = list(zip(o["u"].tolist(),o["v"].tolist(),strict=True))
            facts = list(zip(*(o[k].tolist() for k in ["i","k","tp","fp"]),strict=True))
        summaries.append((vertices,facts))
    return base,summaries


def scaled(base,summaries,ep,family=None):
    weights,data = base
    chosen = range(len(weights)) if family is None else [family]
    den = lcm(*(weights[k] for k in chosen))
    coeff = {k:den//weights[k] for k in chosen}
    tp,fp,fn = (sum(data[k][j]*coeff[k] for k in chosen) for j in range(3))
    if ep in ("SwissTrees","TreeFam-A"):
        if len(chosen)!=1 or den!=1:
            raise ValueError("QfO contingency is not one unit")
        tp,fp,fn = tp+2,fp+2,fn+2
    items = []
    for endpoints,facts in summaries:
        gain,loss = defaultdict(int),defaultdict(int)
        for i,k,t,f in facts:
            if min(t,f)<0 or not 0<=k<len(weights) or not 0<=i<len(endpoints):
                raise ValueError("Invalid costs")
            if k in coeff:
                gain[i] += t*coeff[k]
                loss[i] += f*coeff[k]
        for i,x in gain.items():
            if x>0:
                items.append((*endpoints[i],x,loss[i]))
    return (den,tp,fp,fn),items


def certify(ep,source,items,axis,proof):
    den,tp,fp,fn = source
    cap,guard = proof["b"],proof["lam"]
    pay = dict(proof["prices"])
    if (len(pay)!=len(proof["prices"]) or any(type(x)!=int or x<0
            for x in [cap,guard,*pay.keys(),*pay.values()])):
        raise ValueError("Negative or duplicate price")
    if axis=="f1":
        # p* = tp/(tp+fp) - slack. Use k=(1-p*)/p* = num/div.
        a,d = (11,10**9) if ep=="TreeFam-A" else (1,10**12)
        num = d*fp+a*(tp+fp)
        div = d*tp-a*(tp+fp)
        anchor = cap*(2*tp+fn+fp)-2*tp*UNIT
        factor = 2
    else:
        if axis not in ("precision","recall") or guard:
            raise ValueError("Not a family-wise unconstrained axis")
        num,div = 0,1
        anchor = cap*(tp+(fp if axis=="precision" else fn))-tp*UNIT
        factor = 1
    if div<=0 or (anchor-den*sum(pay.values()))*div < guard*(tp*num-fp*div):
        raise ValueError("Insufficient upper bound")
    for u,v,t,f in items:
        credit = den*sum(pay.get(group,0) for group in {u,v})
        if axis!="recall":
            credit += cap*(t+f)
        if (credit-factor*t*UNIT)*div < guard*(num*t-div*f):
            raise ValueError("Insufficient endpoint prices")
    return F(cap,UNIT)


def evaluate(ep,base,stats,cert):
    start,offers = scaled(base,stats,ep,0 if ep=="SwissTrees" else None)
    count = 0
    if ep=="SwissTrees":
        n = len(base[0])
        means = {}
        for label in ("precision","recall"):
            vals = []
            for k in range(n):
                start,offers = scaled(base,stats,ep,k)
                p = certify(ep,start,offers,label,cert[str(k)+"_"+label])
                count += len(offers)
                vals.append(min(F(1),p))
            means[label] = min(1,sum(vals)/n+F(1,10**8))
        bound = 2/(1/means["precision"]+1/means["recall"])+F(1,10**12)
        expected = 2*n
    else:
        bound = certify(ep,start,offers,"f1",cert["f1"])
        count = len(offers)
        expected = 1
        bound += F(3,10**8) if ep=="TreeFam-A" else F(1,10**12)
    if len(cert)!=expected:
        raise ValueError("Missing verification")
    return min(UNIT,ceil(bound*UNIT)),count


def run(dest):
    clock,tickets,checks = {},{},[]
    dest.mkdir()
    rosters = {"anchors":LEFT,"trees":RIGHT,"combined":LEFT+RIGHT}
    for ds in ("ob","three","qfo"):
        with timed(clock,ds):
            folder,verified = prior("R633b",ds)
            ledger,events = prior("R632",ds)
            if read(folder/"verified.json")["events"]!=events:
                raise ValueError("Unverified evidence")
            tickets[ds] = verified
            for row in rows(folder/"bounds.tsv"):
                scope,ep = row["scope"],row["endpoint"]
                proof = read(folder/f"{ep}_{scope}.json")
                cap,n = evaluate(ep,*raw(ledger,rosters[scope],ep),proof)
                if (F(row["upper_f1"])!=F(cap,UNIT) or len(proof)!=int(row["checks"])):
                    raise ValueError("Dual is invalid")
                checks.append(dict(dataset=ds,scope=scope,endpoint=ep,proofs=len(proof),
                      inequalities=n+len(proof),cap=cap,upper_f1=cap/UNIT))
    panel = {r["endpoint"]:float(r["f1"]) for r in rows(HERE/"R135_scores.tsv") if r["mode"]=="phy"}
    aggregates = []
    for scope in rosters:
        values = [r for r in checks if r["scope"]==scope]
        if sorted(r["endpoint"] for r in values)!=sorted(ENDPOINTS):
            raise ValueError("Incomplete score verification")
        upper = F(sum(r["cap"] for r in values),5*UNIT)
        aggregates.append(dict(scope=scope,upper_mean=float(upper),below_85=upper<F(85,100),
            measured=sum(panel.values())/5,possible_delta=float(upper)-sum(panel.values())/5,
            proofs=sum(r["proofs"] for r in values),
            inequalities=sum(r["inequalities"] for r in values)))
    table(dest/"verified.tsv",checks)
    table(dest/"summary.tsv",aggregates)
    write(dest/"verified.json",dict(dataset="dev",job=os.environ["SLURM_JOB_ID"],
        codes=digest(__file__),parents=tickets,clock=clock,
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
