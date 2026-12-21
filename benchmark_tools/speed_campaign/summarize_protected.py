"""Summarize development receipts after screen_protected.py --read."""
import argparse
import json
from pathlib import Path

from paired_simulations import CONDITIONS, MARGIN, METRICS, checked_score, paired_stats


def summarize(items, seeds, terminal):
    expected = [f"{condition}_{seed}" for seed in seeds for condition in CONDITIONS]
    if (len(items) != len(expected) or sorted(x["index"] for x in items) != list(range(len(expected)))
            or any(x["case"] != expected[x["index"]] or
                   x["condition"] != x["case"].rsplit("_", 1)[0] for x in items)):
        raise ValueError("Incomplete or mixed development panel")
    failed, changes, groups = [], {}, {"overall": [], **{c: [] for c in CONDITIONS}}
    for item in sorted(items, key=lambda x: x["index"]):
        arms = {**item["controls"], "protected": item["result"]}
        scores = {k: checked_score(v, "phy") for k, v in arms.items()}
        if any(v is None for v in scores.values()):
            if any(v != item["result"] for v in arms.values()):
                raise ValueError("Changed completion or failure reason")
            failed.append(item["case"])
            continue
        if len({v["score"]["tp"] + v["score"]["fn"] for v in arms.values()}) != 1:
            raise ValueError("Reference pair counts differ")
        pair = dict(base=scores["exact"], new=scores["protected"])
        groups[item["condition"]].append(pair)
        groups["overall"].append(pair)
        if pair["new"] != pair["base"] or pair["new"] != scores["retree_two"]:
            changes[item["case"]] = scores
    stats = {c: paired_stats(pairs) for c, pairs in groups.items()}
    review = {c: [m for m in METRICS if s["delta"][m] < -MARGIN-1e-12]
              for c, s in stats.items() if s["n"]}
    result = dict(terminal=terminal, joint_marker_failures=failed, stats=stats,
                  changed_scores=changes, review={c:v for c,v in review.items() if v})
    if not terminal:
        result["f1_guardrail"] = ("incomplete" if not all(groups.values()) else
                                  "reject" if "f1" in review["overall"] else "within_margin")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("screens", type=Path, nargs="+")
    parser.add_argument("--terminal-indels", action="store_true")
    args = parser.parse_args()
    items, shared = [], None
    for root in args.screens:
        manifest = json.loads((root/"manifest.json").read_text())
        indices = manifest.pop("indices")
        if manifest["terminal"] != args.terminal_indels or (shared and manifest != shared):
            raise ValueError("Mixed screen settings")
        shared = manifest
        rows = [json.loads(p.read_text()) for p in root.glob("*/checked.json")]
        if sorted(x["index"] for x in rows) != sorted(indices):
            raise ValueError("Missing or unexpected simulation")
        items.extend(rows)
    seeds = range(20261101, 20261103 if args.terminal_indels else 20261111)
    print(json.dumps(summarize(items, seeds, args.terminal_indels), indent=2))


if __name__ == "__main__":
    main()
