"""R885: explain the QfO recall gap on common labels, not by subtracting unpaired counts."""
from itertools import permutations
from math import fsum, isclose

import numpy as np

from common import HERE
from endpoint_tables import keyed
from product_effects import ARMS, REPS, SEED
from report import table
from validation_register import records


def verify(yes,no,paths,labels):
    y,n = (keyed(group,"unit","cross",*ARMS) for group in (yes,no))
    positive = {r["unit"]:int(r["positive"]) for r in labels}
    if (set(positive)!={k[0] for k in y} or not {k[0] for k in n}<=set(positive)
            or len(paths)!=7*3*len(labels) or len(labels)!=len(positive)):
        raise ValueError("Label inventory")
    for k,rows in (("tp",yes),("fp",no)):
        for row in rows:
            profile = [int(row[a]) for a in ARMS]
            if (int(row["count"])<1 or k!=row["kind"] or row["cross"] not in ("0","1") or
                    not int(row["cross"]) and any(profile) or k=="fp" and not any(profile) or
                    any(v not in (0,1,2,3,6,7) for v in profile)):
                raise ValueError("Unexpected product representation")
        for r in paths:
            observed = sum(int(row["count"]) for row in rows
                           if row["unit"]==r["unit"] and row[r["arm"]]==r["mask"])
            if observed!=int(r[k]):
                raise ValueError("Different marginal")
    for name,p in positive.items():
        if sum(int(r["count"]) for r in yes if r["unit"]==name)!=p:
            raise ValueError("Missing positive label")
    return positive


def losses(rows,winner,other,place):
    def matches(r):
        a,b = int(r[winner]),int(r[other])
        return bool(a & 4) and not b & 4 and (place=="any" or bool(b & 2)==(place=="inside"))
    return sum(int(r["count"]) for r in rows if matches(r))


def measure(endpoint,yes,no,positive):
    order = sorted(positive)
    tree = endpoint!="VGNC"
    if len(order)!=(18 if endpoint=="SwissTrees" else 1):
        raise ValueError("Wrong resampling units")
    draws = np.random.default_rng(SEED).integers(18,size=(REPS,18)) if len(order)==18 else None
    reference = keyed(records("R883_scores",endpoint=endpoint,product="native"),"arm")
    result = []
    for before,after in permutations(ARMS,2):
        rates = []
        for place in ("outside","inside","any"):
            t = [losses([r for r in yes if r["unit"]==label],before,after,place) for label in order]
            f = losses(no,before,after,place)
            m = [n/(positive[label]+4*tree) for n,label in zip(t,order,strict=True)]
            interval = (None,None)
            if draws is not None:
                interval = np.quantile(np.asarray(m)[draws].mean(1),[.025,.975])
            rates.append(dict(endpoint=endpoint,called=before,missed=after,other_group=place,
                              tp=sum(t),fp=f,units=len(t),draws=REPS if draws is not None else 0,
                              recall_mass=fsum(m)/len(order),low=interval[0],high=interval[1]))
        for k in ("tp","fp","recall_mass"):
            if not isclose(rates[0][k]+rates[1][k],rates[2][k],rel_tol=0,abs_tol=1.e-14):
                raise ValueError("Nonadditive decomposition")
        result.extend(rates)
    for r in result:
        a,b = r["called"],r["missed"]
        if r["other_group"]!="any":
            continue
        rev, = [z for z in result if z["called"]==b and z["missed"]==a and z["other_group"]=="any"]
        for k in ("tp","fp","recall"):
            v = k if k!="recall" else "recall_mass"
            expected = float(reference[a,][k])-float(reference[b,][k])
            if not isclose(r[v]-rev[v],expected,rel_tol=0,abs_tol=1.0001e-8 if tree else 1.e-14):
                raise ValueError("Endpoint discrepancy")
    return result


def run():
    items = []
    for k in ("VGNC","SwissTrees","TreeFam-A"):
        yes,no,links,labels = [records(n,endpoint=k) for n in
                               ("R884_positive","R884_negative","R882_paths","R828_labels")]
        positive = verify(yes,no,links,labels)
        items.extend(measure(k,yes,no,positive))
    table(HERE/"R885_losses.tsv",items)


if __name__=="__main__":
    run()
