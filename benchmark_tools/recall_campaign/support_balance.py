"""R777. Count direct matches in either HMM search without double-counting repeats."""
from collections import defaultdict
from itertools import product
from math import fsum,isfinite

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import check,records


ENDPOINTS = ("VGNC","SwissTrees","TreeFam-A")
FUNCTIONAL = ("GO","EC","FAS")
SIGNALS = ("primary","supplement_only","neither")
KEY = ("source","primary","novel")


def bind():
    src, = records("R776_binding")
    for k,job in (("original","R053"),("gather","R327"),("probe","R769b")):
        receipt, = records(job+"_jobs",dataset="qfo")
        if src[k]!=receipt["sha256"]:
            raise ValueError("Changed directed-hit inventory")
    row, = records("R769b_joins")
    if (row["first"]!=src["primary"] or row["second"]!=src["additional"] or
            int(src["novel"])+int(row["same"])!=int(src["additional"]) or row["different"]!="0"):
        raise ValueError("Primary duplicates were not excluded")
    for mode in ("seq","phy"):
        cli, = records("R711_cli",study="qfo",mode=mode,arm="recovery")
        if (cli["recovery_candidates"]!=src["tested"] or cli["significant_hits"]!=src["primary"]
                or cli["recovery_significant_hits"]!=src["additional"]):
            raise ValueError("Unmatched primary or supplementary search")


def support(primary,novel):
    a,b = int(primary),int(novel)
    if min(a,b)<0 or a+b>2:
        raise ValueError("Overlapping directed searches")
    return "primary" if a else "supplement_only" if b else "neither"


def sum_fields(data,*fields):
    return {k:sum(int(row[k]) for row in data) for k in fields}


def index(rows):
    by_main,by_signal = defaultdict(list),defaultdict(list)
    for (source,primary,novel),row in rows.items():
        by_main[source,primary].append(row)
        by_signal[source,support(primary,novel)].append(row)
    return by_main,by_signal


def count_bins(ep,rows):
    baseline = keyed(records("R700_bins",endpoint=ep,before="none"),"after","directions")
    by_main,by_signal = index(rows)
    if set(baseline)!=set(by_main):
        raise ValueError("Missing evidence class")
    for key,parts in by_main.items():
        prior = baseline[key]
        for k in ("added","tp","fp","unlabelled"):
            if int(prior["predicted" if k=="added" else k])!=sum(int(r[k]) for r in parts):
                raise ValueError("Does not reconcile with raw reference counts")
        for row in parts:
            values = [int(row[k]) for k in ("tp","fp","unlabelled")]
            if min(values)<0 or sum(values)!=int(row["added"]) or not sum(values):
                raise ValueError("Invalid reference counts")
    for source,signal in product(sorted({k[0] for k in rows}),SIGNALS):
        counts = sum_fields(by_signal[source,signal],"added","tp","fp","unlabelled")
        known = counts["tp"]+counts["fp"]
        yield dict(endpoint=ep,source=source,support=signal,**counts,known=known,
                   ppv=counts["tp"]/known if known else None)


def functional_bins(metric,rows):
    contrast, = records("R774_transitions",metric=metric,after="recovery")
    prior = keyed(records("R774_channels",metric=metric,after="recovery",change="added"),
                  "source","directions")
    by_main,by_signal = index(rows)
    if set(prior)!=set(by_main):
        raise ValueError("Missing functional stratum")

    def summarize(parts):
        values = sum_fields(parts,"submitted","scored")
        n,total = values["scored"],fsum(float(r["total"]) for r in parts)
        cost = (total-n*float(contrast["retained_mean_after"]))/int(contrast["sample_after"])
        return dict(**values,mean=total/n if n else None,contribution=cost)

    for key,parts in by_main.items():
        for r in parts:
            if (not 0<=int(r["scored"])<=int(r["submitted"]) or not isfinite(float(r["total"]))
                    or (not int(r["scored"]) and float(r["total"]))):
                raise ValueError("Invalid functional bin")
        for k,v in summarize(parts).items():
            if v is not None:
                check(v,prior[key][k],k)
            elif prior[key][k]!="NA":
                raise ValueError("Unmeasured functional score")
    for source,signal in product(sorted({k[0] for k in rows}),SIGNALS):
        yield dict(metric=metric,source=source,support=signal,**summarize(by_signal[source,signal]))


def run():
    bind()
    calls,scores = records("R776_counts"),records("R776_levels")
    if {r["endpoint"] for r in calls}!=set(ENDPOINTS) or {r["metric"] for r in scores}!=set(FUNCTIONAL):
        raise ValueError("Missing assessment")
    counts,levels = [],[]
    reference = None
    for field,conditions,rows,k,compute,out in (
            ("endpoint",ENDPOINTS,calls,"added",count_bins,counts),
            ("metric",FUNCTIONAL,scores,"submitted",functional_bins,levels)):
        for condition in conditions:
            data = keyed([r for r in rows if r[field]==condition],*KEY)
            population = {key:v[k] for key,v in data.items()}
            if reference is not None and population!=reference:
                raise ValueError("Different denominators")
            reference = population
            out.extend(compute(condition,data))
    table(HERE/"R777_pairs.tsv",counts)
    table(HERE/"R777_function.tsv",levels)


if __name__=="__main__":
    run()
