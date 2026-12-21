"""Verify two development replays and summarize where true pairs diverge."""
import argparse
import csv
import json
from pathlib import Path
from statistics import mean

from compare_profiles import read
from panel_check import canonical, read_groups
from simulation_screen import CONDITIONS, cases, prepare


MISSES = ("no_candidate", "nonsignificant", "direct_hit", "within_family")


def check_counts(item, score):
    if (any(item[k] != score[k] for k in ("tp", "fp", "fn"))
            or item["tp"] + item["fn"] != item["truth"]
            or sum(item[k] for k in MISSES) != item["fn"]
            or item["together"] != item["tp"] + item["within_family"]
            or not 0 <= item["hits"] <= item["searched"] <= item["truth"]
            or not 0 <= item["indirect_tp"] <= item["tp"]
            or min(item[k] for k in MISSES) < 0):
        raise ValueError("Inconsistent true pair counts")


def marker_coverage(groups, owners, missing):
    if not missing or not missing < set(owners.values()):
        raise ValueError("Unknown missing species")
    internal = bridges = singles = 0
    for group in groups:
        taxa = {owners[g] for g in group}
        if not taxa & missing:
            continue
        single_copy = len(taxa) == len(group) and len(taxa) >= 2
        if taxa - missing:
            bridges += 1
            singles += single_copy
        else:
            internal += single_copy
    if singles:
        raise ValueError("Unexpected single-copy bridge")
    return dict(taxa=sorted(missing), internal_single_copy=internal,
                bridges=bridges, single_copy_bridges=singles)


def summarize(items):
    completed = [r for r in items if r["status"] == "complete"]
    report = {}
    for condition in ("overall", *CONDITIONS):
        rows = [r for r in completed if condition == "overall" or r["condition"] == condition]
        report[condition] = dict(
            cases=len(rows), **{k:sum(r[k] for r in rows) for k in
                                ("truth", "tp", "fp", "fn", "indirect_tp", *MISSES)},
            mean_coverage={k:mean(r[k]/r["truth"] for r in rows)
                           for k in ("searched", "hits", "together", "tp")})
    return report


def verify(archive, previous, current, original, candidate):
    cases_in = cases(archive)
    groups = []
    for path, build in ((original, read(previous/"manifest.json")["original"]),
                        (candidate, read(current/"manifest.json")["code"])):
        with path.open() as f:
            if json.loads(next(f)) != dict(build=build, cases=len(cases_in)):
                raise ValueError("Unexpected replay build or case count")
            groups.append([json.loads(row) for row in f])
    rows = groups[0]
    if len(rows) != len(cases_in) or groups[1] != rows:
        raise ValueError("Incomplete or different candidate replays")
    failures = {}
    for i, (row, run) in enumerate(zip(cases_in, rows)):
        name, truth, _, owners, _ = prepare(archive, row)
        dest = previous/name/"original"
        receipt = read(dest/"result.json")
        if (run["index"], run["seed"], run["condition"], run["status"], run["truth"]) != (
                i, row["seed"], row["condition"], receipt["status"], len(truth["ortholog_pairs"])):
            raise ValueError("Case mismatch")
        if run["status"] == "complete":
            check_counts(run, receipt["score"])
        elif run["status"] == "no_connected_markers":
            if "tp" in run or any(k in run for k in MISSES):
                raise ValueError("Imputed failure")
            missing = set(receipt["reason"].rsplit(": ", 1)[1].split(", "))
            path = dest/"out/orthohmm_working_res/phylogeny_candidate_superfamilies.txt"
            families = canonical(read_groups(path, False), owners)
            failures[name] = marker_coverage(families, owners, missing)
        else:
            raise ValueError("Unknown status")
    return rows, failures


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "previous", "current", "original", "candidate"):
        p.add_argument(name, type=Path)
    p.add_argument("--table", type=Path)
    args = p.parse_args()
    rows, failures = verify(args.archive, args.previous, args.current, args.original, args.candidate)
    result = dict(failures=failures, counts=summarize(rows))
    if args.table:
        with args.table.open("x", newline="") as f:
            fields = ("index", "condition", "seed", "status", "truth", "searched", "hits",
                      "together", "tp", "fp", "fn", "indirect_tp", *MISSES, "candidate_sha256")
            writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    print(json.dumps(result, allow_nan=False))
