"""Summarize independently audited simulation receipts, paired within mode."""
from itertools import product
from math import isclose
from statistics import mean

from benchmark_tools.reproduce_simulation_panels import CONDITIONS, METRICS


MODES = ("seq", "phy")
BUILDS = ("base", "new")
MARGIN = 0.005


def checked_score(record, mode):
    status = record["status"]
    if status != "complete":
        if (status != "no_connected_markers" or mode != "phy" or not record.get("reason")
                or "score" in record):
            raise ValueError("Unexpected failure or imputed score")
        return None
    score = record["score"]
    tp, fp, fn = (score[k] for k in ("tp", "fp", "fn"))
    if (not record["checks"]["scientific_files"] or any(
            type(x) is not int or x < 0 for x in (tp, fp, fn)) or tp+fp == 0 or tp+fn == 0):
        raise ValueError("Invalid simulation outcome")
    ratios = dict(precision=tp/(tp+fp), recall=tp/(tp+fn), f1=2*tp/(2*tp+fp+fn))
    if not all(isclose(score[k], v, abs_tol=1e-12, rel_tol=0) for k,v in ratios.items()):
        raise ValueError("Simulation score differs from counts")
    return ratios


def paired_stats(pairs):
    if not pairs:
        return dict(n=0)
    means = {arm: {k: mean(row[arm][k] for row in pairs) for k in METRICS} for arm in BUILDS}
    changes = {k: [row["new"][k]-row["base"][k] for row in pairs] for k in METRICS}
    counts = {k: dict(worse=sum(d < -1e-12 for d in values),
                      better=sum(d > 1e-12 for d in values)) for k,values in changes.items()}
    return dict(n=len(pairs), means=means, delta={k: mean(d) for k,d in changes.items()},
                directions=counts)


def summarize(items, seeds, *, exact_phy):
    """Keep all expected cases, including failures, and never pool modes."""
    index = {(x["condition"], x["seed"]): x for x in items}
    if (len(set(seeds)) != len(seeds) or not seeds or len(index) != len(items)
            or index.keys() != set(product(CONDITIONS, seeds))):
        raise ValueError("Incomplete or duplicate condition-by-seed panel")
    report = dict(master_seeds=len(seeds), cases=len(items), inapplicable=[])
    ready = {}
    for key, item in index.items():
        if item["status"] == "inapplicable":
            if (item["condition"] not in ("missing20", "uneven_taxa", "taxon_count_control")
                    or not item.get("reason") or item.get("arms")):
                raise ValueError("Invalid projection exclusion")
            report["inapplicable"].append(dict(condition=key[0], seed=key[1], reason=item["reason"]))
            continue
        if item["status"] != "ready" or set(item["arms"]) != {
                b+"-"+m for b,m in product(BUILDS, MODES)}:
            raise ValueError("Missing or unexpected simulation arm")
        references = {r["score"]["tp"] + r["score"]["fn"] for r in item["arms"].values()
                      if r["status"] == "complete"}
        if len(references) > 1:
            raise ValueError("Different reference counts across simulation arms")
        ready[key] = item["arms"]

    for mode in MODES:
        exclusions, pairs = [], {}
        completed = dict.fromkeys(BUILDS, 0)
        for (condition, seed), arms in ready.items():
            records = {b: arms[b+"-"+mode] for b in BUILDS}
            scores = {b: checked_score(record, mode) for b, record in records.items()}
            for b in BUILDS:
                completed[b] += scores[b] is not None
            if None in scores.values():
                kind = ("joint" if all(v is None for v in scores.values()) else
                        "new_failure" if scores["new"] is None else "recovery")
                exclusions.append(dict(condition=condition, seed=seed, kind=kind,
                    reasons={b:r["reason"] for b,r in records.items() if not scores[b]}))
                continue
            if mode == "seq" or exact_phy:
                if (scores["base"] != scores["new"] or
                        records["base"]["checks"] != records["new"]["checks"] or
                        records["base"]["score"] != records["new"]["score"]):
                    raise ValueError("Exact optimization changed predictions")
            pairs[condition, seed] = scores

        stats = {"overall": paired_stats(list(pairs.values()))}
        for cond in CONDITIONS:
            stats[cond] = paired_stats([v for (c, _),v in pairs.items() if c == cond])
        review = {c: [k for k,d in group["delta"].items() if d < -MARGIN-1e-12]
                  for c,group in stats.items() if group["n"]}
        if (any(x["kind"] == "new_failure" for x in exclusions)
                or "f1" in review.get("overall", [])):
            gate = "reject"
        elif any(not s["n"] for s in stats.values()):
            gate = "incomplete"
        elif any(review.values()) or any(x["kind"] == "recovery" for x in exclusions):
            gate = "review"
        else:
            gate = "within_margin"
        report[mode] = dict(completed=completed, exclusions=exclusions, stats=stats,
                            conditional=bool(exclusions or report["inapplicable"]),
                            review={k:v for k,v in review.items() if v}, gate=gate)
    return report
