"""Paired omission of one RefOG contribution, keeping the scored universe fixed."""
import argparse
import json
import math
from pathlib import Path

from evaluate_replay import assessment


def weighted(rows, omit=None):
    columns = ("true_positive", "false_positive", "false_negative")
    tp, fp, fn = (sum(r[k]/(r["genes"]-1) for r in rows if r["refog"] != omit) for k in columns)
    if tp + fn <= 0:
        raise ValueError("No reference pairs")
    return dict(precision=100*tp/(tp+fp) if tp+fp else 0.0, recall=100*tp/(tp+fn),
                f_score=200*tp/(2*tp+fp+fn))


def sensitivity(before, after):
    result = assessment(before, after)
    if before["refogs"] < 2:
        raise ValueError("Need at least two groups")
    a, b = (d["refog_records"] for d in (before, after))
    for rows, scores in ((a, before), (b, after)):
        for k, v in weighted(rows).items():
            if not math.isclose(v, scores[k], rel_tol=0, abs_tol=1e-8):
                raise ValueError("Wrong aggregate "+k)
    changes = {k: [] for k in weighted(a)}
    for row in a:
        left, right = weighted(a, row["refog"]), weighted(b, row["refog"])
        for k in changes:
            changes[k].append(right[k]-left[k])
    result["omissions"] = {k: dict(low=min(d), high=max(d), below_margin=sum(
        x < -0.5-1e-10 for x in d)) for k, d in changes.items()}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control", type=Path)
    parser.add_argument("trials", type=Path, nargs="+")
    args = parser.parse_args()

    def details(folder):
        return json.loads((folder/"replay.json").read_text())["score"]["details"]

    control = details(args.control)
    if control["refogs"] != 70:
        raise ValueError("Incomplete OrthoBench panel")
    print(json.dumps({str(p): sensitivity(control, details(p)) for p in args.trials},
                     indent=2, allow_nan=False))
