"""R920. Taxonomic influence on the scores, not robustness to inferred input changes."""
from itertools import combinations
from types import SimpleNamespace

import numpy as np

from common import HERE
from endpoint_tables import keyed
from panel import ENDPOINTS
from report import table
from scores import flatten
from validation_register import M, records


ARMS = {
    "s0": ("OrthoHMM2-Seq", "control"), "s1": ("OrthoHMM2-Seq", "recovery"),
    "p0": ("OrthoHMM2-Phy", "control"), "p1": ("OrthoHMM2-Phy", "recovery"),
    "of": ("OrthoFinder-Phy", "external"),
}
COMPARISONS = {"seq": ("s1", "s0"), "phy": ("p1", "p0"), "head_to_head": ("p1", "of")}
SHAPE = dict(zip(ENDPOINTS, [(12,70), (4,1), (49,18), (15,1), (12,1)]))


def incidence(ep, taxa, units, rows):
    """Exact integer sufficient statistics. Include off-diagonal and within-species labels."""
    if not rows or not taxa or units < 1:
        raise ValueError("No reference data")
    div = {}
    seen = set()
    spread = {}
    for row in rows:
        i, a, b, size, n = [int(row[k]) for k in ("unit","x","y","divisor","positive")]
        if ((i,a,b) in seen or not 0 <= i < units or a > b or not {a,b} <= taxa
                or size < 1 or div.setdefault(i, size) != size or n < 0
                or (ep != "OrthoBench" and size != 1)):
            raise ValueError("Invalid stratum")
        seen.add((i,a,b))
        cells = np.array([(int(row[k+"_tp"]), int(row[k+"_fp"])) for k in ARMS])
        if (cells < 0).any() or (cells[:,0] > n).any() or not (n or cells.any()):
            raise ValueError("Impossible incidence")
        spread.setdefault((a,b), np.zeros((units, len(ARMS), 3), np.int64))[i] = np.column_stack(
            [cells, n-cells[:,0]])
    if len(div) != units or {x for h in spread for x in h} != taxa:
        raise ValueError("Missing units or taxa")
    ref = SimpleNamespace(name=ep, macro=ep in ("SwissTrees","TreeFam-A"),
                          groups={i: range(size+1) for i,size in div.items()})
    return ref, spread


def deleted(taxa, spread):
    """Inclusion-exclusion: incident mass for a two-taxon set counts (a,b) only once."""
    total = sum(spread.values())
    incident = {a: sum(data for key, data in spread.items() if a in key) for a in taxa}
    yield (), total
    for a in sorted(taxa):
        yield (a,), total-incident[a]
    for h in combinations(sorted(taxa), 2):
        yield h, total-incident[h[0]]-incident[h[1]]+spread.get(h, 0)


def measures(ref, counts):
    total = counts.sum(axis=0)
    if (counts < 0).any() or np.ptp(total[:,0]+total[:,2]) != 0:
        raise ValueError("Changed denominator")
    if not ref.macro and (np.any(total[:,0]+total[:,1] == 0) or not sum(total[0,::2])):
        raise ValueError("Empty pooled rate")
    return int(sum(total[0,::2])), {k:flatten(ref,c) for k,c in zip(ARMS,counts.transpose(1,0,2),strict=True)}


def check_full(ep, estimate, total):
    for k, (tool, arm) in ARMS.items():
        row, = records("R668_scores",endpoint=ep,configuration=tool,arm=arm)
        if (tuple(float(row[m]) for m in M) != estimate[k] or
                tuple(int(row[m]) for m in ("tp","fp","fn")) != tuple(total[k])):
            raise ValueError(("Full score changed",ep,k))


def values(ep):
    single = keyed(records("R162_sensitivity",endpoint=ep,subset="drop_taxon"),"mode","index")
    taxa = {int(i) for _,i in single}
    n, units = SHAPE[ep]
    if len(taxa) != n:
        raise ValueError("Different taxon count")
    ref, spread = incidence(ep,taxa,units,records("R919_counts",endpoint=ep))
    for omitted, counts in deleted(taxa,spread):
        positives, score = measures(ref,counts)
        if not omitted:
            check_full(ep,score,dict(zip(ARMS,counts.sum(axis=0),strict=True)))
            continue
        if len(omitted)==1:
            for mode in ("seq","phy"):
                row = single.pop((mode,str(omitted[0])))
                for tag,arm in zip(("selected","control"), COMPARISONS[mode],strict=True):
                    if tuple(float(row[tag+"_"+m]) for m in M) != score[arm]:
                        raise ValueError(("Different one-taxon rate",ep,mode,omitted,tag))
        yield "+".join(map(str,omitted)), len(omitted), positives, score
    if single:
        raise ValueError("Unused comparisons")


def summary(ep, data):
    for k in (1,2):
        series = [(d,n,s) for d,w,n,s in data if w == k]
        for mode, (end, start) in COMPARISONS.items():
            delta = {d:tuple(a-b for a,b in zip(s[end],s[start],strict=True)) for d,_,s in series}
            if len(delta)!=len(series) or not delta:
                raise ValueError("Missing or duplicate series")
            both = sum(p<0 and f<0 for p,_,f in delta.values())
            positive = [n for _,n,_ in series]
            for j, metric in enumerate(M):
                vals = [v[j] for v in delta.values()]
                def subsets(limit):
                    return ";".join(d for d,v in delta.items() if v[j]==limit)
                yield dict(endpoint=ep,omitted=k,comparison=mode,metric=metric,subsets=len(vals),
                           positive_min=min(positive),positive_max=max(positive),both_p_f1_lower=both,
                           lower=sum(x<0 for x in vals),ties=vals.count(0),higher=sum(x>0 for x in vals),
                           minimum=min(vals),maximum=max(vals),argmin=subsets(min(vals)),argmax=subsets(max(vals)))


def run():
    for table_id in ("R919_counts","R162_sensitivity"):
        if {r["endpoint"] for r in records(table_id)} != set(ENDPOINTS):
            raise ValueError("Changed endpoints")
    table(HERE/"R920_contrasts.tsv", [r for e in ENDPOINTS for r in summary(e,list(values(e)))])
