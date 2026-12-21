"""Read back simulation screens, checking common support before scoring deltas."""
import argparse
import json
from pathlib import Path
from statistics import mean

from simulation_screen import (ARMS, CONDITIONS, METHOD, PANEL, PANELS, cases,
                               check_arms, digest, failure, oh_check, prepare, score)

METRICS = ("f1", "precision", "recall")


def historical(root, row, prepared):
    if row["status"] == "complete":
        name, truth, _, owners, species = prepared
        folder = root/"benchmarks/results/publication_variable_native_methods_v3"/name/METHOD
        artifact, = row["prediction_artifacts"]
        if digest(folder/"orthohmm_phylogeny/orthohmm_pairwise_orthologs.tsv") != artifact["sha256"]:
            raise ValueError("Archived pairs changed")
        if score(folder, truth, owners, species) != row["score"]:
            raise ValueError("Archived score differs")


def read_case(path, index, row, prepared):
    item = json.loads((path/"checked.json").read_text())
    if (item["index"], item["condition"], item["seed"], item["truth"], item["archived_status"]) != (
            index, row["condition"], row["seed"], row["truth_sha256"], row["status"]):
        raise ValueError("Dataset or status changed")
    _, truth, records, owners, species = prepared
    check_arms(item["arms"])
    for arm in ARMS:
        stored = item["arms"][arm]
        run = path/arm
        if stored != json.loads((run/"result.json").read_text()):
            raise ValueError("Receipt differs")
        inputs = {file.name: digest(file) for file in (run/"input").iterdir()}
        if inputs != {Path(record["path"]).name: record["sha256"] for record in records}:
            raise ValueError("CLI inputs differ")
        if stored["status"] == "no_connected_markers":
            if stored != failure(1, (run/"native.log").read_text()):
                raise ValueError("Marker failure changed")
            continue
        actual = oh_check(run, True, set(owners))
        actual.pop("stages_wall_s")
        for key in ("phylogeny_candidate_superfamilies.txt", "phylogeny_candidate_merges.json",
                    "orthohmm_edges.txt"):
            actual[key] = digest(run/"out/orthohmm_working_res"/key)
        if actual != stored["checks"] or score(run/"out", truth, owners, species) != stored["score"]:
            raise ValueError("Native predictions or scores differ")
    return item


def summarize(items, expected):
    by_index = {x["index"]: x for x in items}
    if len(by_index) != len(items) or not by_index.keys() <= set(range(expected)):
        raise ValueError("Duplicate or invalid index")
    failed, completed, status_changes = [], [], []
    for item in items:
        arms = item["arms"]
        check_arms(arms)
        success = arms["original"]["status"] == "complete"
        (completed if success else failed).append(item)
        if success != (item["archived_status"] == "complete"):
            status_changes.append(item["index"])
    stats = {}
    for condition in ("overall", *CONDITIONS):
        group = [x for x in completed if condition == "overall" or x["condition"] == condition]
        if not group:
            continue
        scores = {arm: {k: mean(x["arms"][arm]["score"][k] for x in group) for k in METRICS}
                  for arm in ARMS}
        delta = {k: scores["famsa"][k]-scores["original"][k] for k in METRICS}
        stats[condition] = dict(n=len(group), means=scores, delta=delta)
    pending = sorted(set(range(expected))-by_index.keys())
    review = [c for c, s in stats.items() if min(s["delta"].values()) < -.005-1e-12]
    complete = not pending and all(c in stats for c in CONDITIONS) and not status_changes
    return dict(planned=expected, pending=pending, complete_cases=len(completed),
                common_marker_failures=[x["index"] for x in failed],
                archived_status_changes=status_changes, statistics=stats,
                review=review, f1_guardrail=("pending" if not complete else
                    "reject" if stats["overall"]["delta"]["f1"] < -.005-1e-12 else "within_margin"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("screens", nargs="*", type=Path)
    args = p.parse_args()
    root = args.archive.resolve()
    rows = cases(root)
    locations = {}
    shared = None
    for screen in args.screens:
        meta = json.loads((screen/"manifest.json").read_text())
        indices = meta.pop("indices")
        meta.pop("cpus")
        if meta["panel"] != PANELS[PANEL]["sha256"] or (shared and shared != meta):
            raise ValueError("Different tools, builds or panel")
        shared = meta
        for i in indices:
            if i not in range(len(rows)):
                raise ValueError("Invalid case")
            row = rows[i]
            path = screen/f"{row['condition']}_{row['seed']}"
            if (path/"checked.json").exists():
                if i in locations:
                    raise ValueError("Multiple receipts for a case")
                locations[i] = path
    items = []
    for i, row in enumerate(rows):
        prepared = prepare(root, row)
        historical(root, row, prepared)
        if i in locations:
            items.append(read_case(locations[i], i, row, prepared))
    print(json.dumps(summarize(items, len(rows)), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
