"""R844. Recompute score-prefix summaries from compact integer certificates."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from statistics import mean

from boundary_table import N_UNITS,oracle
from common import HERE
from endpoint_tables import keyed
from panel import ENDPOINTS
from report import table
from validation_register import M,check,records


ORDERS = ("absolute_any","absolute_both","relative_any","relative_both")
SOURCES = ("whole","outside")
SCOPES = (("local","all"),("local","open"),("local","guarded"),
          ("common","open"),("common","guarded"))
KEYS = ("endpoint","source","order","scope","choice")


def guard(ep,before,after):
    if ep in ("TreeFam-A","SwissTrees"):
        return oracle(ep,after,"zero")[0]>=oracle(ep,before,"zero")[0]
    def masses(data):
        return tuple(sum(F(r[x],r["divisor"]) for r in data) for x in ("tp","fp"))
    t,f = masses(before)
    a,b = masses(after)
    return a*f>=b*t


def apply(ep,base,adds,cap,must_all=False):
    if set(adds)-set(range(len(base))) or len(cap)!=len(base):
        raise ValueError("Nonexistent unit")
    after = []
    for i,d in enumerate(base):
        x,y = adds.get(i,(0,0))
        a,b = cap[i]
        if not (0<=x<=a<=d["all_eligible"] and 0<=y<=b and (not must_all or (x,y)==(a,b))):
            raise ValueError("Inconsistent capacity")
        after.append(dict(d,tp=d["tp"]+x,fp=d["fp"]+y,fn=d["fn"]-x,all_eligible=d["all_eligible"]-x))
    return after


def unit_counts(ep,src,order,all_rows):
    base,limits = [],[]
    blocks = keyed(records("R839_units",endpoint=ep,mode="phy"),"index")
    both = order.endswith("_both")
    labels = ("two_positive","two_negative") if both else ("positive","negative")
    for i in range(N_UNITS[ep]):
        b = blocks[str(i),]
        data = [all_rows[ep,str(i),s] for s in ("0","1")]
        if any(not 0<=int(r["two_"+k])<=int(r[k]) for k,r in
               product(("positive","negative"),data)):
            raise ValueError("Unpaired count")
        check(b["existing"],sum(int(r["positive"]) for r in data),"opportunities")
        if src=="outside":
            data = data[1:]
        limits.append(tuple(sum(int(r[k]) for r in data) for k in labels))
        base.append(dict(zero=0,**{k:int(b[k]) for k in ("tp","fp","fn","divisor","all_eligible")}))
    return base,limits


def changes():
    rows = keyed(records("R843_units"),*KEYS,"index")
    output = defaultdict(dict)
    for (*group,i),r in rows.items():
        pair = int(r["tp_added"]),int(r["fp_added"])
        if sum(pair)<=0 or i!=str(int(i)):
            raise ValueError("Unexpected empty entry")
        output[tuple(group)][int(i)] = pair
    return output


def checked():
    observations = keyed(records("R843_choice"),*KEYS)
    inventory = keyed(records("R842_inventory"),"endpoint","index","outside")
    adds = changes()
    if (len(observations)!=len(ENDPOINTS)*len(SOURCES)*len(ORDERS)*len(SCOPES)
            or set(adds)-set(observations) or len(inventory)!=2*sum(N_UNITS.values())):
        raise ValueError("Unmatched entries")
    outcomes = {}
    for ep,source,order in product(ENDPOINTS,SOURCES,ORDERS):
        base,limits = unit_counts(ep,source,order,inventory)
        observed = oracle(ep,base,"zero")
        actual, = records("R668_scores",endpoint=ep,configuration="OrthoHMM2-Phy",arm="recovery")
        for key,v in zip(M,observed,strict=True):
            check(v,actual[key],key)
        for scope,choice in SCOPES:
            label = ep,source,order,scope,choice
            r = observations[label]
            is_all = choice=="all"
            counts = adds.get(label,{})
            after = apply(ep,base,counts,limits,is_all)
            rates = oracle(ep,after,"zero")
            allowed = guard(ep,base,after)
            trials,valid,prefix = map(int,(r["trials"],r["admissible"],r["prefix"]))
            if (not 0<valid<=trials or not 0<=prefix<trials or (is_all and prefix!=trials-1)
                 or (choice=="guarded" and not allowed) or (not prefix)!= (not counts)):
                raise ValueError("Invalid rank choice")
            check(int(allowed),r["eligible"],"admissibility")
            for j,k in enumerate(("tp_added","fp_added")):
                check(sum(x[j] for x in counts.values()),r[k],k)
            for key,v in zip(M,rates,strict=True):
                check(v,r[key],key)
            check(rates[2]-observed[2],r["delta_f1"],"change")
            outcomes[label] = rates[2]
        values = lambda s,c:outcomes[ep,source,order,s,c]
        for kind in ("open","guarded"):
            if values("local",kind)<max(values("common",kind),observed[2])-1.e-14:
                raise ValueError("Local maximum below feasible point")
        if values("local","open")<max(values("local","guarded"),values("local","all"))-1.e-14:
            raise ValueError("Impossible unrestricted maximum")
    return outcomes


def result():
    scores = checked()
    initial = [float(r["f1"]) for r in records("R668_scores",configuration="OrthoHMM2-Phy",arm="recovery")]
    def summary(src,method,scope,kind,f):
        return dict(source=src,order=method,scope=scope,choice=kind,**dict(zip(ENDPOINTS,f,strict=True)),
                    five=mean(f),primary=mean(f[:3]),balanced=mean([f[0],mean(f[1:4]),f[4]]),
                    delta=mean(f)-mean(initial))
    result = []
    for src in SOURCES:
        for order in ORDERS:
            for scope,kind in SCOPES:
                f = [scores[ep,src,order,scope,kind] for ep in ENDPOINTS]
                result.append(summary(src,order,scope,kind,f))
        for kind in ("guarded","open"):
            f = [max(scores[ep,src,o,"local",kind] for o in ORDERS) for ep in ENDPOINTS]
            result.append(summary(src,"any","local",kind,f))
    for row in result:
        if row["scope"]=="common":
            threshold = records("R843_choice",**{k:row[k] for k in ("scope","source","order","choice")})
            if len({(r["trials"],r["admissible"]) for r in threshold})!=1 or row["delta"] < -1.e-14:
                raise ValueError("Unmatched common optima")
    return result


def run():
    table(HERE/"R844_summary.tsv",result())


if __name__=="__main__":
    run()
