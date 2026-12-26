"""R531. Compare full-minus-one and all orders, with an independent endpoint audit."""
from collections import defaultdict
from itertools import permutations
from math import fsum, isclose
from statistics import mean

from common import HERE
from panel import rows, ENDPOINTS
from report import table


def attribute(values):
    if set(values)!=set(range(16)):
        raise ValueError("Incomplete factorial")
    effects=defaultdict(list)
    delta=values[15]-values[0]
    for order in permutations(range(4)):
        mask=0
        for i in order:
            new=mask|1<<i
            effects[i].append(values[new]-values[mask])
            mask=new
    assigned=[mean(effects[i]) for i in range(4)]
    if not isclose(fsum(assigned),delta,abs_tol=1e-12):
        raise ValueError("Attribution fails to telescope")
    for i in range(4):
        bit=1<<i
        distinct=[values[j|bit]-values[j] for j in values if not j&bit]
        yield dict(change=delta,average=assigned[i],first=values[bit]-values[0],
                   last=values[15]-values[15-bit],minimum=min(distinct),maximum=max(distinct),
                   positive=sum(x>0 for x in distinct),negative=sum(x<0 for x in distinct))


def readback(score,audit):
    source={(r["mode"],r["endpoint"],r["arm"]):r for r in audit}
    result=defaultdict(dict)
    if len(source)!=20:
        raise ValueError("Incomplete independent panel")
    for r in score:
        mode,ep,mask=r["mode"],r["endpoint"],int(r["mask"])
        if (mode not in ("seq","phy") or ep not in ENDPOINTS
             or mask in result[mode,ep] or not 0<=mask<=15):
            raise ValueError("Unknown or repeated subset")
        names="HCIS" if mode=="seq" else "HCIM"
        if ("".join(k for i,k in enumerate(names) if mask&(1<<i)) or "none")!=r["modules"]:
            raise ValueError("Inconsistent factor coding")
        if mask in (0,15):
            expected=source[mode,ep,"control" if not mask else "recovery"]
            for k in ("tp","fp","fn","precision","recall","f1","groups","singletons","native"):
                field="predicted_cross_species_pairs" if k=="native" else k
                if float(r[k])!=float(expected[field]):
                    raise ValueError((mode,ep,mask,k,r[k],expected[field]))
        result[mode,ep][mask]=r
    if len(result)!=10 or any(len(g)!=16 for g in result.values()):
        raise ValueError("Incomplete panel")
    return result


def run():
    data=readback(rows(HERE/"R530_scores.tsv"),rows(HERE/"R492_audit.tsv"))
    out=[]
    for mode,names in (("seq","HCIS"),("phy","HCIM")):
        for ep in (*ENDPOINTS,"five-way"):
            metrics=("precision","recall","f1") if ep=="five-way" else (
                     "precision","recall","f1","tp","fp","fn","native","groups","singletons")
            for k in metrics:
                eps=ENDPOINTS if ep=="five-way" else (ep,)
                grid={j:mean(float(data[mode,e][j][k]) for e in eps) for j in range(16)}
                for module,effect in zip(names,attribute(grid)):
                    out.append(dict(mode=mode,endpoint=ep,measure=k,module=module,
                                    control=grid[0],recovery=grid[15],**effect))
    table(HERE/"R531_attribution.tsv",out)


if __name__=="__main__":
    run()
