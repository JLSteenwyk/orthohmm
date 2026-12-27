"""R735. Reconcile coverage and conditional scores without requiring raw predictions."""
from itertools import product
from math import isclose, ulp
from pathlib import Path
from statistics import median

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import check, records


METRICS = ("GO", "EC", "FAS")
PHY = "OrthoHMM2-Phy"
APP = {PHY:"phy","OrthoHMM2-Seq":"seq"}


def coverage(entries):
    fractions = []
    proteins = seen = 0
    for r in entries:
        size, n = int(r["proteins"]), int(r["covered"])
        if size <= 0 or not 0 <= n <= size:
            raise ValueError("Impossible protein coverage")
        proteins += size
        seen += n
        fractions.append(n / size)
    return dict(proteins=proteins, covered=seen, coverage=seen/proteins, low=min(fractions),
                median=median(fractions), high=max(fractions))


def audit_score(r):
    n, population, scored = (int(r[k]) for k in ("pairs","population","scored"))
    if not (0 < scored <= population <= n and
            population == (n if r["metric"]=="FAS" else scored)):
        raise ValueError("Scoring denominator")
    shared, changed = int(r["shared"]), int(r["changed"])
    if not 0 <= changed <= shared <= scored:
        raise ValueError("Overlap denominator")
    raw = float(r["raw_mean"])
    left, right = float(r["shared_sum"]),float(r["unshared_sum"])
    check((left+right)/scored,raw,"raw sum")
    # The intersection is sorted by pair, whereas the total is summed
    # in file order. A self-comparison can differ by a few binary ulps.
    if scored==shared and abs(right)<=8*ulp(left):
        right = 0.
    if (not 0 <= left <= shared or not 0 <= right <= scored-shared
            or not 0 <= raw <= 1 or not 0 <= float(r["score"]) <= 1
            or not isclose(raw,float(r["score"]),rel_tol=0,
                           abs_tol=1e-12 if r["metric"]=="FAS" else 5.051e-7)):
        raise ValueError("Score mismatch")
    return scored,raw


def overlap(r, ref):
    n, x = audit_score(r)
    m, y = audit_score(ref)
    shared = int(r["shared"])
    a, b = float(r["shared_sum"]), float(r["phy_shared_sum"])
    if (shared > m or r["metric"]!=ref["metric"] or not 0 <= b <= shared
            or (not int(r["changed"]) and a!=b)
            or (r["metric"]!="FAS" and int(r["changed"]))):
        raise ValueError("Inconsistent scores on shared pairs")
    left = float(r["unshared_sum"]) if n!=shared else 0.
    right = y*m-b if m!=shared else 0.
    if not 0 <= right <= m-shared:
        raise ValueError("Impossible subset of anchor")
    check((right+b)/m,y,"anchor sum")
    # Decompose the difference from the anchor using the common subset as
    # reference; do not treat the samples as independent or compare unseen pairs.
    fields = dict(shared=shared, changed=int(r["changed"]), fraction=shared/n, phy_fraction=shared/m,
                  common_mean=a/shared if shared else None, phy_common_mean=b/shared if shared else None,
                  other_n=n-shared, phy_other_n=m-shared,
                  other_mean=left/(n-shared) if n>shared else None,
                  phy_other_mean=right/(m-shared) if m>shared else None,
                  raw_minus_phy=x-y)
    if shared:
        components = dict(shared_gap=(a-b)/shared,
            mix=(left-(n-shared)*a/shared)/n, phy_mix=(right-(m-shared)*b/shared)/m)
        check(components["shared_gap"]+components["mix"]-components["phy_mix"],x-y,"raw contrast")
    else:
        components = dict(shared_gap=None,mix=None,phy_mix=None)
    return dict(**fields,**components)


def validate(r, count):
    name, metric = r["configuration"], r["metric"]
    if name in APP:
        mode = APP[name]
        v, = records("R175_composition",mode=mode,arm="candidate",metric=metric)
        for a,b in (("score","score"),("raw_mean","raw_mean"),("scored","scored"),("pairs","submitted")):
            check(r[a],v[b],a)
        if r["raw"]!=v["raw_sha256"] or r["binding"]!="scoring_receipt":
            raise ValueError("Changed recovery sample")
        p, = records("R492_audit",mode=mode,arm="recovery",endpoint="VGNC")
        check(count["covered"],p["pair_covered_genes"],"covered")
        check(r["pairs"],p["predicted_cross_species_pairs"],"submitted")
    else:
        v, = records("R667_inventory",study="qfo",configuration=name)
        if v["sha256"]!=r["source"] or r["binding"] not in (
                "execution_hash","later_hash","retrospective_readback"):
            raise ValueError("Changed comparator")
        check(v["expected"],r["pairs"],"external pairs")
        for e in ("VGNC","SwissTrees","TreeFam-A"):
            prior, = records("R668_scores",configuration=name,endpoint=e,arm="external")
            if prior["source"]!=r["source"]:
                raise ValueError("Different comparator submission")
            check(prior["pairs"],r["pairs"],"submission")


def run():
    names = [r["configuration"] for r in records("R668_scores",endpoint="VGNC") if r["arm"]!="control"]
    inputs = {Path(r["filename"]).stem for r in records("R696_inputs",dataset="qfo")}
    species = keyed(records("R734_species"),"configuration","proteome")
    scores = keyed(records("R734_scores"),"configuration","metric")
    if (len(set(names))!=10 or len(inputs)!=78 or not set(APP)<=set(names)
            or set(species)!=set(product(names,inputs)) or set(scores)!=set(product(names,METRICS))):
        raise ValueError("Missing coverage")
    summaries, compared = [], []
    for name in names:
        if (any(species[name,p]["proteins"]!=species[PHY,p]["proteins"] for p in inputs)
                or len({(scores[name,m]["pairs"],scores[name,m]["source"]) for m in METRICS})!=1):
            raise ValueError("Inconsistent panel inputs")
        data = coverage([species[name,p] for p in sorted(inputs)])
        check(data["proteins"],984137,"proteins")
        pairs = int(scores[name,"GO"]["pairs"])
        summary = dict(configuration=name,pairs=pairs,**data)
        for metric in METRICS:
            r = scores[name,metric]
            validate(r,data)
            delta = overlap(r,scores[PHY,metric])
            if name==PHY:
                check(delta["fraction"],1,"self-overlap")
            compared.append(dict(configuration=name,metric=metric,**delta))
            summary[metric]=float(r["score"])
            summary[metric+"_n"]=int(r["scored"])
            summary[metric+"_fraction"]=int(r["scored"])/pairs
        summaries.append(summary)
    table(HERE/"R735_coverage.tsv",summaries)
    table(HERE/"R735_overlap.tsv",compared)


if __name__=="__main__":
    run()
