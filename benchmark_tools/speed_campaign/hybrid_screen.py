"""OrthoBench development-only proxy from two validated family partitions."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

from alignment_screen import LIMIT, POLICY
from evaluate_replay import assessment, topology
from profile_cli import digest, pin_cores
from replay_orthobench import (MERGES, check_result, check_source, phy, score_orthobench,
                              validate_partition)
from schedule_replay import lengths


def eligible(n, longest):
    return n > 16 and longest <= LIMIT


def owners(clusters, constraints):
    owner = {}
    for i, cluster in enumerate(clusters):
        for gene in cluster:
            if gene in owner:
                raise ValueError("Repeated candidate gene")
            owner[gene] = f"Family{i:07d}"
    for row in constraints:
        source = row["source_genes"]
        target = row["target_genes"]
        if not source or not target or len({owner[g] for g in source + target}) != 1:
            raise ValueError("Nonlocal membership constraint")
    return owner


def groups(path, owner):
    result = defaultdict(list)
    seen = set()
    for cluster in phy._read_clusters(path):
        names = {owner[g] for g in cluster}
        if len(names) != 1:
            raise ValueError("Partition crosses a family")
        if seen.intersection(cluster) or len(set(cluster)) != len(cluster):
            raise ValueError("Repeated gene")
        result[names.pop()].append(cluster)
        seen.update(cluster)
    if seen != owner.keys():
        raise ValueError("Missing genes")
    return result


def choose(ref, trial, clusters):
    chosen = set()
    duration = total = 0.
    for path in (ref/"candidate_fastas").glob("Family*.faa"):
        if digest(path) != digest(trial/"candidate_fastas"/path.name):
            raise ValueError("Different family sequences")
        seconds = (ref/"alignments"/path.name).stat().st_mtime - path.stat().st_mtime
        if seconds <= 0:
            raise ValueError("Invalid alignment timestamp")
        total += seconds
        _, longest = lengths(path)
        if eligible(len(clusters[int(path.stem[6:])]), longest):
            chosen.add(path.stem)
            duration += seconds
    return chosen, duration / total


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "adaptive", "out"):
        p.add_argument(key, type=Path)
    args = p.parse_args()
    pin_cores(1)
    args.out.mkdir()
    _, original, _, candidates, constraints = check_source(args.archive)
    trial = json.loads((args.adaptive/"replay.json").read_text())
    if (trial["policy"] != POLICY or trial["merges"] != MERGES or
            trial["candidates"] != digest(candidates)):
        raise ValueError("Unexpected origin or policy")
    old, new = (root/"orthohmm_phylogeny" for root in (original, args.adaptive))
    summaries = [json.loads((d/"reconciliation_summary.json").read_text()) for d in (old, new)]
    check_result(summaries[1], summaries[0])
    if summaries[0]["checkpoint_hits"] or summaries[0]["species_tree_checkpoint_hit"]:
        raise ValueError("Reference used checkpoint")
    for d in (old, new):
        if len(list((d/"candidate_fastas").glob("Family*.faa"))) != summaries[0]["reconciled_families"]:
            raise ValueError("Incomplete panel")
    if topology(old/"species_tree.rooted.nwk") != topology(new/"species_tree.rooted.nwk"):
        raise ValueError("Different rooted species topology")
    clusters = phy._read_clusters(candidates)
    owner = owners(clusters, constraints)
    chosen, work_fraction = choose(old, new, clusters)
    all_families = {f"Family{i:07d}" for i in range(len(clusters))}
    if not chosen or not chosen < all_families:
        raise ValueError("Missing or invalid family selection")
    paths = [root/"orthohmm_working_res/orthohmm_edges_clustered.txt"
             for root in (original, args.adaptive)]
    before, after = [groups(path, owner) for path in paths]
    if before.keys() != all_families or after.keys() != all_families:
        raise ValueError("Changed family coverage")
    output = args.out/"proxy.txt"
    with output.open("x") as f:
        for family in sorted(all_families):
            for group in (after if family in chosen else before)[family]:
                print(*group, file=f)
    partition = validate_partition(candidates, output)
    ref, mixed = [score_orthobench(args.archive, path) for path in (paths[0], output)]
    if ref["details"]["refogs"] != 70:
        raise ValueError("Expected all 70 reference families")
    info = dict(diagnostic_only=True, eligible_for_timing=False, selected=len(chosen),
                archived_duration_fraction=work_fraction, inputs=list(map(digest, paths)),
                output=digest(output), partition=partition,
                **assessment(ref["details"], mixed["details"]))
    (args.out/"screen.json").write_text(json.dumps(info, indent=2))
    print(json.dumps(info))


if __name__ == "__main__":
    main()
