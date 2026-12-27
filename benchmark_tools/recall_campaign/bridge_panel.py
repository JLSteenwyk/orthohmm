"""R923. Fixed-rule comparisons with unchanged nonintervened datasets."""
from types import SimpleNamespace

import numpy as np

from common import HERE
from endpoint_tables import keyed, values
from exchange_summary import balance, counts, interval, N
from matched_frontiers import score
from panel import aggregate, ENDPOINTS
from report import table
from scores import flatten
from split_limit import QFO, RATES, PHY
from validation_register import records


ORDER = ("protein","block","incident","any_hit","speciation","uncertain")
SEED = 61921


def anchor(name):
    raw = records("BENCHMARK_SUMMARY",experiment=name)
    results = keyed(raw,"mode","benchmark")
    names = {k for k,_ in results}
    if len(names)!=(10 if name=="R138" else 2) or len(results)!=len(names)*len(ENDPOINTS):
        raise ValueError("Incomplete panel")
    return {m:{e:values(results[m,e]) for e in ENDPOINTS} for m in names}


def projections(old,new):
    if (min(old.min(),new.min())<0 or np.any(new[:,:2]<old[:,:2])
            or not np.array_equal(new[:,::2].sum(1),old[:,::2].sum(1))):
        raise ValueError("Not additive within units")
    optimistic = new.copy()
    optimistic[:,1] = old[:,1]
    return (("observed",new),("perfect_additions",optimistic))


def by_unit(data, rule, ep, field, size):
    return np.array([[int(data[rule,ep,str(j)][field+k]) for k in ("tp","fp","fn")]
                     for j in range(size)])


def metrics():
    audit = keyed(records("R922_audit"),"rule")
    labels = keyed(records("R922_scores"),"rule","endpoint")
    units = keyed(records("R922_units"),"rule","endpoint","unit")
    if (len(audit),len(labels),len(units))!=(6,18,120):
        raise ValueError("Incomplete panel")
    prior = keyed(records("R668_scores",configuration=PHY,arm="recovery"),"endpoint")
    boot = np.random.default_rng(SEED).multinomial(18,np.full(18,1/18),N)
    original,previous,unscored = {},{},{}
    estimates,intervals = [],[]
    totals = 0
    identities = set()
    for label in ORDER:
        detail = audit[label,]
        identities.add(detail["event_hash"])
        totals += int(detail["new_pairs"])
        if (totals!=int(detail["added"]) or totals!=int(detail["calls"])-int(detail["old_calls"])
                or int(detail["new_events"])>int(detail["new_pairs"]) or len(identities)!=1):
            raise ValueError("Incomplete event accounting")
        for ep in QFO:
            old,after = prior[ep,],labels[label,ep]
            before_unscored = int(after["unscored"])-int(after["added_unscored"])
            if not 0 <= unscored.setdefault(ep,before_unscored)==before_unscored <= int(detail["old_calls"]):
                raise ValueError("Unscored keys changed")
            result = balance(after,dict(old,unscored=before_unscored),detail)
            ref = SimpleNamespace(name=ep,macro=ep!="VGNC")
            n = 18 if ep=="SwissTrees" else 1
            x,y = (by_unit(units,label,ep,k,n) for k in ("old_",""))
            if (not np.array_equal(original.setdefault(ep,x),x) or
                    not np.array_equal(counts(old),x.sum(0)) or not np.array_equal(counts(after),y.sum(0))
                    or values(old)!=flatten(ref,x) or result!=flatten(ref,y)
                    or np.any(y[:,:2]<previous.get(ep,x)[:,:2])):
                raise ValueError("Incorrect units or order")
            previous[ep] = y
            for kind,w in projections(x,y):
                point = flatten(ref,w)
                delta = np.subtract(point,values(old))
                estimates.append(dict(rule=label,kind=kind,endpoint=ep,**dict(zip(RATES,point)),
                                  **dict(zip(("delta_"+k for k in RATES),delta))))
                if n>1:
                    draws = score(ep,np.stack([x,w],axis=1),None,boot)
                    intervals.extend(interval(draws[:,1]-draws[:,0],delta,n,SEED,rule=label,kind=kind,endpoint=ep))
    return estimates, intervals


def panel(estimates, order=ORDER, kinds=("observed","perfect_additions"), primary="block"):
    base = anchor("R138")
    r002 = anchor("R002")
    controls = {"R138":base[PHY],"historical":anchor("historical")[PHY],"R002":r002[PHY]}
    chosen = aggregate(base)[PHY]
    old = aggregate({**base, **r002})[PHY]
    for ep in ("OrthoBench","Three Kingdoms"):
        ref, = records("R492_audit",mode="phy",arm="recovery",endpoint=ep)
        if int(ref["species"])>=50 or values(ref)!=base[PHY][ep]:
            raise ValueError("Other panels not guaranteed unchanged")
    full = keyed(estimates,"rule","kind","endpoint")
    if len(full)!=len(order)*len(kinds)*len(QFO) or primary not in order:
        raise ValueError("Incomplete rule grid")
    for label in order:
        for kind in kinds:
            y = base[PHY].copy()
            for ep in QFO:
                y[ep] = values(full[label,kind,ep])
            now = aggregate({**base,PHY:y})[PHY]
            flags = {}
            for tag, x in controls.items():
                for k in (0,2):
                    flags[tag+"_min_d"+RATES[k]] = min(y[e][k]-x[e][k] for e in ENDPOINTS)
            gains = [y[e][1]-controls["R002"][e][1]>=.02 for e in ENDPOINTS]
            target = sum(gains)>=2 and any(gains[:3])
            stable = min(flags.values())>=0 and y["Three Kingdoms"][0]==1
            delta = now["mean_F1"]-chosen["mean_F1"]
            point = stable and target and now["mean_rank"]<old["mean_rank"] and delta>=.002
            lead = label==primary and kind=="observed"
            yield dict(rule=label,kind=kind,primary=int(lead),**now,**flags,delta_mean=delta,
                       delta_rank=now["mean_rank"]-chosen["mean_rank"],recall_goal=int(target),
                       no_loss=int(stable),effect=int(delta>=.002),pass_point=int(point),eligible=int(lead and point))


def run():
    detail,windows = metrics()
    summary = list(panel(detail))
    table(HERE/"R923_effects.tsv",detail)
    table(HERE/"R923_paired.tsv",windows)
    table(HERE/"R923_panel.tsv",summary)
