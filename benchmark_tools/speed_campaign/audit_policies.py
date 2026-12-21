"""Independently check fresh policy predictions and paired simulation scores."""
import argparse
import csv
import json
from pathlib import Path
from statistics import mean

from alignment_screen import alternative_command, pilot_command
from panel_run import command_for
from simulation_audit import METRICS
from simulation_policies import (CONDITIONS, METHODS, PANEL, PANELS, POLICIES, PROTOCOL, UPSTREAM,
                                 WRAPPER, cases, check, digest, evidence, reference)
from simulation_screen import failure, oh_check, score


def read(path):
    return json.loads(path.read_text())


def commands(run, arm, manifest):
    return command_log(run/"out", arm, manifest)


def command_log(out, arm, manifest):
    tools = {Path(p).name: p for p in manifest["tools"]}
    policy = read(out/"policy.json")
    required = ["mafft", "kalign"] if arm == "kalign" else ["mafft"]
    programs = {tools[k]:manifest["tools"][tools[k]] for k in required}
    if policy["programs"] != programs or policy["source"] != manifest["screen"]:
        raise ValueError("Wrong policy tools or source")
    tree = out/"orthohmm_phylogeny"
    pending = {p.absolute() for d in (tree, tree/"species_tree_inference")
               for p in (d/"candidate_fastas").glob("*.faa")}
    fallbacks = 0
    with (out/"commands.jsonl").open() as log:
        for line in log:
            row = json.loads(line)
            path = Path(row["path"])
            if path.absolute() not in pending:
                raise ValueError("Unexpected or repeated alignment")
            pending.remove(path.absolute())
            if arm == "kalign":
                expected, _, _ = alternative_command(path, arm, tools)
                fallbacks += expected[0] == tools["mafft"]
            else:
                expected = pilot_command(arm, tools, path)
            if expected != row["command"]:
                raise ValueError("Wrong alignment command")
    if pending:
        raise ValueError("Missing alignment command")
    return fallbacks


def validate_case(root, archive, previous, index, row, terminal, manifest):
    baseline, prepared = reference(archive, row, index, previous, terminal)
    name, truth, inputs, owners, species = prepared
    folder = root/name
    item = read(folder/"checked.json")
    if (index, row["condition"], row["seed"], row["truth_sha256"], row["status"]) != tuple(
            item[k] for k in ("index", "condition", "seed", "truth", "archived_status")):
        raise ValueError("Changed simulation case")
    check(item["arms"], item["evidence"], baseline)
    for arm, data in item["arms"].items():
        run = folder/arm
        recorded = read(run/"command.json")
        expected = command_for("new-phy", run, recorded[0], "mafft")
        expected[expected.index("-c")+1] = "4"
        if arm != "exact":
            kalign, = [t for t in manifest["tools"] if Path(t).name == "kalign"]
            expected[1:3] = [str(WRAPPER), arm, kalign]
        if expected != recorded:
            raise ValueError("Mislabeled policy CLI")
        if read(run/"result.json") != data or evidence(run, arm) != item["evidence"][arm]:
            raise ValueError("Modified policy receipt")
        if {p.name:digest(p) for p in (run/"input").iterdir()} != {
                Path(x["absolute_path"]).name:x["sha256"] for x in inputs}:
            raise ValueError("Modified CLI inputs")
        if data["status"] == "no_connected_markers":
            if data != failure(1, (run/"native.log").read_text()):
                raise ValueError("Invalid marker failure")
            continue
        if arm != "exact":
            count = commands(run, arm, manifest)
            if arm == "kalign":
                item["fallbacks"] = count
        actual = oh_check(run, True, set(owners))
        actual.pop("stages_wall_s")
        for key in UPSTREAM:
            if key != "phylogeny_candidate_seeds.tsv":
                actual[key] = item["evidence"][arm][key]
        if actual != data["checks"] or score(run/"out", truth, owners, species) != data["score"]:
            raise ValueError("Native simulation outcomes changed")
    return item


def summarize(items, expected, terminal):
    indices = {x["index"] for x in items}
    if len(items) != len(indices) or not indices <= set(range(expected)):
        raise ValueError("Duplicate or out-of-range indices")
    pending = sorted(set(range(expected)) - indices)
    failed, scored, drift = [], [], []
    for x in items:
        status = x["arms"]["exact"]["status"]
        if status not in ("complete", "no_connected_markers") or set(x["arms"]) != set(METHODS):
            raise ValueError("Unexpected status or missing policy")
        if any(y["status"] != status for y in x["arms"].values()):
            raise ValueError("Completion status mismatch")
        ok = status == "complete"
        if ok != (x["archived_status"] == "complete"):
            drift.append(x["index"])
        if ok:
            scored.append(x)
        else:
            failed.append(x["index"])
    groups = {}
    for condition in ("overall", *CONDITIONS):
        rows = [x for x in scored if condition == "overall" or x["condition"] == condition]
        if not rows:
            continue
        means = {a:{k:mean(x["arms"][a]["score"][k] for x in rows)
                    for k in METRICS} for a in METHODS}
        delta = {a:{k:means[a][k]-means["exact"][k] for k in METRICS} for a in POLICIES}
        groups[condition] = dict(n=len(rows), means=means, delta=delta)
    complete = not pending and not drift and all(c in groups for c in CONDITIONS)
    review = {arm:[c for c,g in groups.items() if min(g["delta"][arm].values()) < -.005-1e-12]
              for arm in POLICIES}
    result = dict(pending=pending, common_marker_failures=failed, status_changes=drift,
                  completed=len(scored), review=review, statistics=groups,
                  fallbacks=sum(x["fallbacks"] for x in scored), terminal=terminal)
    if not terminal:
        result["f1_guardrail"] = {
            a:("pending" if not complete else "reject" if
               groups["overall"]["delta"][a]["f1"] < -.005-1e-12 else "within_margin")
            for a in POLICIES}
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("previous", type=Path)
    p.add_argument("screens", type=Path, nargs="+")
    p.add_argument("--terminal-indels", action="store_true")
    p.add_argument("--table", type=Path)
    args = p.parse_args()
    rows = cases(args.archive)
    if args.terminal_indels:
        rows = rows[:2*len(CONDITIONS)]
    shared = None
    items = []
    for root in args.screens:
        root = root.resolve()
        meta = read(root/"manifest.json")
        indices = meta.pop("indices")
        meta.pop("cpus")
        if (meta["perturbation"] != (PROTOCOL if args.terminal_indels else None)
                or meta["panel"] != PANELS[PANEL]["sha256"] or meta["policies"] != POLICIES
                or meta["wrapper"] != digest(WRAPPER)
                or meta["screen"] != digest(WRAPPER.with_name("alignment_screen.py"))
                or any(digest(Path(k)) != v for k,v in meta["tools"].items())
                or (shared and shared != meta)):
            raise ValueError("Simulation build, policy, tools or protocol changed")
        shared = meta
        for index in indices:
            if index not in range(len(rows)):
                raise ValueError("Not a development case")
            items.append(validate_case(root, args.archive, args.previous, index, rows[index],
                                       args.terminal_indels, meta))
    report = summarize(items, len(rows), args.terminal_indels)
    if args.table:
        if report["pending"]:
            raise ValueError("Cannot export partial results")
        with args.table.open("x", newline="") as handle:
            keys = ["index","condition","seed"]
            metrics = ["tp","fp","fn",*METRICS]
            writer = csv.DictWriter(handle, fieldnames=keys+["arm","status",*metrics,"scientific_files"],
                                    delimiter="\t", lineterminator="\n", restval="NA")
            writer.writeheader()
            for x in sorted(items, key=lambda item:item["index"]):
                for arm in METHODS:
                    data = x["arms"][arm]
                    row = {k:x[k] for k in keys}
                    if data["status"] == "complete":
                        row.update({k:data["score"][k] for k in metrics})
                        row["scientific_files"] = data["checks"]["scientific_files"]
                    writer.writerow(dict(row, arm=arm, status=data["status"]))
    print(json.dumps(report, allow_nan=False))


if __name__ == "__main__":
    main()
