"""R905. Where did the observed graph difference arise? No reassignment or tuning."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from statistics import mean

import numpy as np

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import check, records


ARMS = ("hmm","diamond")
METRICS = ("precision","recall","f1")
STAGES = ("direct_hits","rbnh_edges","rbnh_components","initial",
          "multipass_edges","multipass_components","multipass","final")
CASES = ("baseline", "divergent", "divergent_turnover", "missing20",
         "taxon_count_control", "turnover", "uneven_taxa")
SEEDS = tuple(map(str,range(20261106,20261111)))
AXES = {"direct":("both","own_only","other_only","neither"),
        "path":("same_edges","shared_hits","arm_hits","other_edge","unconnected"),
        "other_path":("1","0")}


def rates(row):
    t,e,m = (int(row[k]) for k in ("tp","fp","fn"))
    if min(t,e,m)<0 or not (t+e and t+m):
        raise ValueError("invalid denominators")
    return dict(precision=Fraction(t,t+e),recall=Fraction(t,t+m),f1=Fraction(2*t,2*t+e+m))


def decomposition(a,b,dt,de):
    n = int(a["tp"])+int(a["fn"])
    if n != int(b["tp"])+int(b["fn"]):
        raise ValueError("different positives")
    q = Fraction(sum(int(s[k]) for s in (a,b) for k in ("tp","fp")),2)
    x,y = rates(a),rates(b)
    dq = dt+de
    return dict(precision=(dt-(x["precision"]+y["precision"])*dq/2)/q,
                recall=Fraction(dt,n), f1=(2*dt-(x["f1"]+y["f1"])*dq/2)/(n+q))


def binned(pair,details):
    stats = Counter()
    for row in details:
        arm = row["arm"]
        if (arm not in ARMS or any(row[k] not in v for k,v in AXES.items()) or
                min(int(row["tp"]),int(row["fp"]))<0 or
                int(row["tp"])+int(row["fp"])==0 or
                (row["path"]=="same_edges" and row["other_path"]=="0")):
            raise ValueError("invalid stratum")
        for axis in AXES:
            for k in ("tp","fp"):
                stats[axis,row[axis],arm+"_"+k] += int(row[k])
    a,b = pair
    for k in ("truth_sha","genes","shared_sha","common_tp","common_fp","positives"):
        if a[k]!=b[k]:
            raise ValueError("not paired")
    for axis,names in AXES.items():
        total = Counter()
        delta = Counter()
        for name in names:
            values = {k:stats[axis,name,k] for k in ("hmm_tp","hmm_fp","diamond_tp","diamond_fp")}
            total.update(values)
            effect = decomposition(a,b,values["hmm_tp"]-values["diamond_tp"],
                                    values["hmm_fp"]-values["diamond_fp"])
            delta.update(effect)
            yield axis,name,dict(**values,**effect)
        for arm,row in zip(ARMS,pair):
            for k in ("tp","fp"):
                if int(row[k])!=total[arm+"_"+k]+int(row["common_"+k]):
                    raise ValueError("discordance balance")
        for m in METRICS:
            if delta[m]!=rates(a)[m]-rates(b)[m]:
                raise ValueError("decomposition")


def inputs():
    counts = keyed(records("R904_counts"),"condition","seed","arm")
    stages = keyed(records("R904_stages"),"condition","seed","arm","stage")
    expected = set(product(CASES,SEEDS,ARMS))
    if set(counts)!=expected or set(stages)!=set(product(CASES,SEEDS,ARMS,STAGES)):
        raise ValueError("incomplete comparison")
    for key,row in stages.items():
        k = key[:-1]
        if int(row["tp"])+int(row["fn"])!=int(counts[k]["positives"]):
            raise ValueError("truth size")
        for name,value in rates(row).items():
            check(value,row[name],name)
        if key[-1]=="final" and any(row[f]!=counts[k][f] for f in ("tp","fp","fn")):
            raise ValueError("final counts")
    frequency = records("R904_grid")
    earlier = [r for r in frequency if r["split"]=="calibration"]
    chosen, = [r for r in earlier if r["chosen"]=="1"]
    final, = [r for r in frequency if r["split"]=="reporting"]
    optimum = min(earlier,key=lambda r:(abs(Fraction(r["exact_difference"])),float(r["cutoff"])))
    if len(frequency)!=16 or len(earlier)!=15 or chosen!=optimum or not (
            float(final["cutoff"])==float(chosen["cutoff"])==1.e-40):
        raise ValueError("selection")
    for arm in ARMS:
        members = [r for key,r in counts.items() if key[2]==arm]
        check(mean(float(r["homology_recall"]) for r in members),final[arm+"_recall"],"earlier recall")
        for name in ("homolog_hits","nonhomolog_hits"):
            check(sum(int(r[name]) for r in members),final[arm+"_"+name],name)
    moves = keyed(records("R904_paths"),"condition","seed","arm","path","direct","other_path")
    strata = defaultdict(list)
    for k,row in moves.items():
        if k[:3] not in expected:
            raise ValueError("extra arm")
        strata[k[:2]].append(row)
    pieces = defaultdict(list)
    for key in product(CASES,SEEDS):
        for axis,name,values in binned([counts[key+(arm,)] for arm in ARMS],strata[key]):
            pieces[axis,name].append(dict(condition=key[0],**values))
    return counts,pieces


def report(counts,pieces):
    effects,contributions = [],[]
    weights = np.random.Generator(np.random.PCG64(20260927)).multinomial(5,[.2]*5,size=20000)
    for condition in (*CASES,"overall"):
        groups = (condition,) if condition!="overall" else CASES
        n = len(groups)*5
        for (axis,part),rows in pieces.items():
            active = [r for r in rows if r["condition"] in groups]
            if len(active)!=n:
                raise ValueError("missing strata")
            pooled = {k:sum(r[k] for r in active) for k in ("hmm_tp","hmm_fp","diamond_tp","diamond_fp")}
            delta = {m+"_delta":float(mean(r[m] for r in active)) for m in METRICS}
            contributions.append(dict(condition=condition,axis=axis,part=part,cases=n,**pooled,**delta))
        for m in (*METRICS,"homology_recall"):
            def value(v):
                return rates(v)[m] if m in METRICS else float(v[m])
            data = np.array([[float(mean(value(counts[g,s,a]) for g in groups))
                              for s in SEEDS] for a in ARMS])
            d = data[0]-data[1]
            lo,hi,alo,ahi = (None,)*4
            if m in METRICS:
                # Paired histories, not individual pairs. No intervals for the matching diagnostic.
                draws = weights @ d / 5.
                lo,hi = np.quantile(draws,[.025,.975])
                if m=="f1":
                    alo,ahi = np.quantile(draws,[.025/8,1-.025/8])
                for axis in AXES:
                    check(sum(r[m+"_delta"] for r in contributions
                              if r["condition"]==condition and r["axis"]==axis),d.mean(),m)
            effects.append(dict(condition=condition,cases=n,metric=m,hmm=data[0].mean(),diamond=data[1].mean(),
                                delta=d.mean(),low=lo,high=hi,adjusted_low=alo,adjusted_high=ahi,
                                **{f"delta_{s}":v for s,v in zip(SEEDS,d)}))
    return effects,contributions


def run():
    effects,contributions = report(*inputs())
    table(HERE/"R905_effects.tsv",effects)
    table(HERE/"R905_contributions.tsv",contributions)


if __name__=="__main__":
    run()
