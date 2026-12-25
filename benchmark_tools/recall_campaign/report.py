"""Regenerate compact benchmark and resource tables from checked run receipts."""
import csv
from pathlib import Path

from common import HERE, REC, SPEED, read, digest
from panel import ENDPOINTS, load, aggregate, verify_table


def table(path, rows):
    if not rows:
        raise ValueError("Empty report")
    fields = dict.fromkeys(k for row in rows for k in row)
    with Path(path).open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(fields), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: "NA" if row.get(k) is None else row[k] for k in fields} for row in rows)


def baseline_panel():
    result = load()
    for dataset in ("ob", "three", "qfo"):
        arms = read(REC / f"results/R002-{dataset}/verified.json")["arms"]
        for mode in ("seq", "phy"):
            for label, r in arms[mode]["endpoints"].items():
                if not r["verified_native_score"] and (mode != "seq" or dataset != "qfo"):
                    raise ValueError("Missing validation")
                result["OrthoHMM2-" + mode.title()][label] = tuple(r[k] for k in ("precision", "recall", "f1"))
    return result


def comparison(name, panel, baseline):
    results, summary = [], []
    metrics = aggregate(panel)
    for mode in ("OrthoHMM2-Seq", "OrthoHMM2-Phy"):
        stats = metrics[mode]
        for label in ENDPOINTS:
            p, r, f = panel[mode][label]
            p0, r0, f0 = baseline[mode][label]
            results.append(dict(experiment=name, mode=mode, benchmark=label, precision=p,
                                recall=r, f1=f, d_precision=p-p0, d_recall=r-r0, d_f1=f-f0,
                                rank=stats[label + "_rank"], frontier=stats[label + "_PR_frontier"]))
        summary.append(dict(experiment=name, mode=mode, **{k: stats[k] for k in
            ("mean_F1", "primary_mean_F1", "dataset_balanced_F1", "mean_rank", "primary_joint_frontier")}))
    return results, summary


def main():
    verify_table()
    current = baseline_panel()
    results, summary = [], []
    for name, panel in (("historical", load()), ("R002", current)):
        a, b = comparison(name, panel, current)
        results.extend(a)
        summary.extend(b)
    table(HERE / "BENCHMARK_SUMMARY.tsv", results)
    table(HERE / "AGGREGATES.tsv", summary)
    resources, manifest = [], []
    for d in ("ob", "three", "qfo"):
        path = REC / f"results/R002-{d}/verified.json"
        data = read(path)
        for m in ("seq", "phy"):
            row = data["arms"][m]
            resources.append(dict(dataset=d, mode=m, wall_s=row["wall_s"], cpu_s=row["cpu_s"],
                peak_process_tree_rss_bytes=row["peak_process_tree_rss_bytes"],
                **row["groups"], native_pairs=data["n_pairs"] if m == "phy" else None,
                **{key + "_s": val["wall_s"] for key, val in row["stages"].items()}))
            manifest.append(dict(dataset=d, mode=m, scoring_job=data["job"], receipt=digest(path),
                     groups=row["sha"], native_pairs=data["native_sha"] if m == "phy" else None))
    table(HERE / "BASE_RESOURCES.tsv", resources)
    table(HERE / "BASE_PRODUCTS.tsv", manifest)


if __name__ == "__main__":
    main()
