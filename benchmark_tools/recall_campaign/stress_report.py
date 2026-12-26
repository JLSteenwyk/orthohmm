"""R174. Paired seed effects on all successful stress inputs, plus complete histories."""
from collections import Counter, defaultdict
import numpy as np

from common import HERE, REC, read, digest
from panel import rows
from report import table
from screen_report import cost

CONDITIONS = ("turnover", "divergent_turnover")
ARMS = ("previous_one_margin", "log_excess_1.25_one")


def paired(arm, condition, subset):
    by_seed = defaultdict(list)
    for r in subset:
        by_seed[int(r["seed"])].append(r)
    k = 2 if condition == "both" else 1
    blocks = [by_seed[s] for s in sorted(by_seed) if len(by_seed[s]) == k]
    data = [r for b in blocks for r in b]
    n = len(blocks)
    if not n:
        return []
    tp, fp = [sum(int(r["d_"+v]) for r in data) for v in ("tp", "fp")]
    rng = np.random.default_rng(61125)
    index = rng.integers(n, size=(20000, n))
    summary = []
    for key in ("precision", "recall", "f1"):
        values = np.array([np.mean([float(r[key]) for r in b]) for b in blocks])
        delta = np.array([np.mean([float(r["d_"+key]) for r in b]) for b in blocks])
        ci = np.quantile(delta[index].mean(axis=1), [.025, .975]) if n > 1 else (None, None)
        summary.append(dict(experiment=arm, condition=condition, seeds=n, cases=len(data), metric=key,
                            control=float(np.mean(values-delta)), candidate=float(values.mean()),
                            delta=float(delta.mean()), low=ci[0], high=ci[1],
                            declines=int(np.sum(delta < 0)), improvements=int(np.sum(delta > 0)),
                            tp_added=tp, fp_added=fp, marginal_precision=tp/(tp+fp) if tp+fp else None))
    return summary


def aggregate(results, attempts):
    observed = Counter((int(r["seed"]),r["condition"],r["experiment"]) for r in results)
    required = Counter((int(r["seed"]),r["condition"],arm)
                       for r in attempts if r["status"] == "complete" for arm in ARMS)
    if required != observed or any(n != 1 for n in observed.values()):
        raise ValueError("Not all successful inputs or arms appear exactly once")
    summary = []
    for arm in ARMS:
        for condition in (*CONDITIONS, "both"):
            subset = [r for r in results if r["experiment"] == arm and
                      (condition == "both" or r["condition"] == condition)]
            summary.extend(paired(arm, condition, subset))
    return summary


def audit():
    root = REC / "simulation/stress"
    tip = root / "verified.json"
    generation = read(tip)
    if digest(root / "manifest.json") != generation["manifest"] or len(generation["history"]) != 10:
        raise ValueError("Missing history matches")
    inputs = {(r["seed"], r["condition"]): r for r in generation["datasets"]}
    intended = {(s, c) for s in range(73261701, 73261711) for c in CONDITIONS}
    if set(inputs) != intended:
        raise ValueError("Wrong seeds")
    jobs = [dict(id="R172", manifest=generation["manifest"], **cost(tip))]
    results, attempts = [], []
    for index in range(4):
        folder = REC / f"results/R173bp{index}-stress"
        receipt = folder / "verified.json"
        files = read(receipt)["files"]
        meta = read(folder / "inputs.json")
        if (meta["index"] != index or meta["manifest"] != digest(tip)
                or any(digest(folder / k) != sha for k, sha in files.items())):
            raise ValueError("Unverified output")
        jobs.append(dict(id=f"R173bp{index}", manifest=digest(tip), **cost(receipt)))
        for r in rows(folder / "attempts.tsv"):
            item = inputs.pop((int(r["seed"]), r["condition"]))
            path = folder / r["case"]
            events = read(path / "events.json") if r["status"] == "complete" else {}
            attempts.append(dict(**r, **events, truth_sha256=item["truth_sha256"],
                                 log_sha256=digest(path / "native.log"),
                                 audit_sha256=digest(path / "audit.json") if r["status"] == "complete" else None))
        if "scores.tsv" in files:
            results.extend(rows(folder / "scores.tsv"))
    if inputs:
        raise ValueError("Missing input")
    summary = aggregate(results, attempts)
    table(HERE / "R173_jobs.tsv", jobs)
    table(HERE / "R173_attempts.tsv", attempts)
    if summary:
        table(HERE / "R173_scores.tsv", results)
        table(HERE / "R174_clusters.tsv", summary)


if __name__ == "__main__":
    audit()
