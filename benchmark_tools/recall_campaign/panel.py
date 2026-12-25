"""Check the matched manuscript panel and substitute complete trial arms, never cherry-pick."""
import csv
from math import isclose
from statistics import mean

from common import HERE, digest

SOURCE = HERE.parent / "results/matched_comparator_panel_final_20261219/benchmark_precision_recall_f1.tsv"
S4 = HERE.parents[1] / "manuscript/orthohmm2_nar_20261220/Table_S4.tsv"
ENDPOINTS = ("OrthoBench", "VGNC", "SwissTrees", "TreeFam-A", "Three Kingdoms")
NAMES = ("OrthoBench", "QfO VGNC", "QfO SwissTrees", "QfO TreeFam-A (supporting)",
         "Three Kingdoms (supplementary)")


def rows(path):
    with path.open() as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def prf(p, r):
    return p, r, 2 * p * r / (p + r) if p + r else 0.


def frontier(points, i):
    current = points[i]
    return not any(other != current and all(x >= y for x, y in zip(other, current))
                   for other in points.values())


def rank(scores, value):
    return 1 + sum(x > value for x in scores) + (sum(x == value for x in scores) - 1) / 2


def load():
    if digest(SOURCE) != "36acb9fa5e3a938540e0d887a412a3eb1c3362beac7115c441f757a47c851f75":
        raise ValueError("Changed matched source")
    panel = {}
    for row in rows(SOURCE):
        endpoint = ENDPOINTS[NAMES.index(row["Benchmark"])]
        arm = panel.setdefault(row["Configuration"], {})
        p, r, f = (float(row[k]) for k in ("Precision", "Recall", "F1"))
        if endpoint in arm or not (0 <= p <= 1 and 0 <= r <= 1 and abs(prf(p, r)[2] - f) < 1e-11):
            raise ValueError(row)
        arm[endpoint] = p, r, f
    if len(panel) != 10 or any(set(arm) != set(ENDPOINTS) for arm in panel.values()):
        raise ValueError("Incomplete panel")
    return panel


def aggregate(panel):
    result = {}
    primary = {name: tuple(arm[k][2] for k in ENDPOINTS[:3]) for name, arm in panel.items()}
    for name, arm in panel.items():
        f = [arm[k][2] for k in ENDPOINTS]
        out = dict(mean_F1=mean(f), primary_mean_F1=mean(f[:3]),
                   dataset_balanced_F1=mean([f[0], mean(f[1:4]), f[4]]),
                   primary_joint_frontier=frontier(primary, name))
        for k in ENDPOINTS:
            out[k + "_F1"] = arm[k][2]
            out[k + "_rank"] = rank([m[k][2] for m in panel.values()], arm[k][2])
            out[k + "_PR_frontier"] = frontier({i: x[k][:2] for i, x in panel.items()}, name)
        out["mean_rank"] = mean(out[k + "_rank"] for k in ENDPOINTS)
        result[name] = out
    return result


def verify_table():
    result = aggregate(load())
    seen = set()
    for row in rows(S4):
        name = row.pop("configuration")
        if set(row) != set(result[name]) or name in seen:
            raise ValueError(name)
        seen.add(name)
        for key, expected in result[name].items():
            if isinstance(expected, bool):
                ok = row[key] == str(expected)
            else:
                ok = isclose(float(row[key]), expected, rel_tol=0, abs_tol=2e-15)
            if not ok:
                raise ValueError((name, key, row[key], expected))
    if seen != set(result):
        raise ValueError("Missing S4 row")
    return result


if __name__ == "__main__":
    for key, x in verify_table().items():
        print(key, x["mean_F1"], x["mean_rank"])
