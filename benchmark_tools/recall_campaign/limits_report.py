"""Summarize bounds and omission diagnostics without treating them as predictions."""
from statistics import mean
from common import HERE, REC, digest, read
from other_reports import collect
from panel import ENDPOINTS, rows
from report import table


def limits():
    collect("R161", ["ob", "three", "qfo"], ["bounds"])
    collect("R162", ["ob", "three", "qfo"], ["strata", "sensitivity"])
    dest = REC/"results/R162-qfo"
    if digest(dest/"dependency.tsv") != read(dest/"verified.json")["files"]["dependency.tsv"]:
        raise ValueError("Missing dependency analysis")
    table(HERE/"R162_dependency.tsv", list(rows(dest/"dependency.tsv")))
    bounds = list(rows(HERE/"R161_bounds.tsv"))
    sensitivity = list(rows(HERE/"R162_sensitivity.tsv"))
    exposure, influence = [], []
    for m in ("seq", "phy"):
        for scope in ("filtered", "all_proposals", "no_link_limit"):
            v = [r for r in bounds if r["mode"] == m and r["scope"] == scope]
            if sorted(x["endpoint"] for x in v) != sorted(ENDPOINTS):
                raise ValueError("Incomplete reachability table")
            exposure.append(dict(mode=m, scope=scope, endpoints=len(v),
                  **{k:mean(float(x[k]) for x in v) for k in ("actual_f1","upper_f1","room_f1")}))
        for endpoint in ENDPOINTS:
            t = [r for r in sensitivity if r["mode"] == m and r["endpoint"] == endpoint
                 and r["subset"] == "drop_taxon"]
            for metric in ("precision", "recall", "f1"):
                values = [float(x["d_"+metric]) for x in t]
                influence.append(dict(mode=m, endpoint=endpoint, metric=metric, n=len(values),
                           negative=sum(v < 0 for v in values), minimum=min(values), maximum=max(values)))
    table(HERE/"R161_limits.tsv", exposure)
    table(HERE/"R162_taxa.tsv", influence)


if __name__ == "__main__":
    limits()
