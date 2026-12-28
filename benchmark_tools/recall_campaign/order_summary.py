"""R985. Compare six paired order blocks to the fixed R957 reference."""
from itertools import permutations
from statistics import median
from math import isfinite

from common import HERE
from report import table
from validation_register import records


def decision(checks):
    gain,p = checks["stable"]
    stable = gain>=.03 and p>=.10
    x,y = checks["packed"]
    if x>=.10 and y>=.30 and (not stable or x-gain>=.05):
        return "packed"
    return "stable" if stable else "pair"


def comparison(rows,ref):
    methods = ("pair","stable","packed")
    active = {(int(r["block"]),int(r["position"])):r for r in rows}
    if len(rows)!=18 or len(active)!=18:
        raise ValueError("Incomplete comparison")
    groups = []
    for i,order in enumerate(permutations(methods),1):
        by = {}
        for j,name in enumerate(order,1):
            r = active[i,j]
            if (name!=r["method"] or any(r[k]!=ref[k] for k in ("inputs","ranks","ranked"))
                    or not all(isfinite(float(r[k])) and float(r[k])>0
                               for k in ("cpu_s","wall_s","cumulative_process_kib"))):
                raise ValueError("Different order, input, score or cost")
            by[name] = r
        groups.append(by)
    ans,checks = [],{}
    for metric in ("cpu_s","wall_s"):
        original = [float(g["pair"][metric]) for g in groups]
        for name in ("stable","packed"):
            other = [float(g[name][metric]) for g in groups]
            diff = [a-b for a,b in zip(original,other)]
            frac = [1-b/a for a,b in zip(original,other)]
            if metric=="cpu_s":
                checks[name] = median(diff),median(frac)
            ans.append(dict(metric=metric,candidate=name,original=median(original),alternative=median(other),
                            saving=median(diff),minimum=min(diff),maximum=max(diff),
                            fraction=median(frac),faster=sum(q>0 for q in diff)))
    chosen = decision(checks)
    return [dict(**r,decision=chosen) for r in ans]


def run():
    ref, = records("R957_runs",sample="ob4",block="0",implementation="new")
    table(HERE/"R985_effects.tsv",comparison(records("R984_runs"),ref))


if __name__=="__main__":
    run()
