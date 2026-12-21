"""Verify a fresh OrthoBench phylogeny replay and assess its primary gate."""
import argparse
from collections import Counter
import json
from pathlib import Path

from Bio import Phylo
from profile_cli import digest
from replay_orthobench import check_source, check_result, score_orthobench, validate_partition, MERGES, PRODUCTS


def topology(path):
    tree = Phylo.read(path, "newick")
    tips = [x.name for x in tree.get_terminals()]
    if len(tips) != len(set(tips)) or not all(tips):
        raise ValueError("Missing or repeated tree tip")
    return {frozenset(x.name for x in node.get_terminals()) for node in tree.find_clades()}


def f1(item):
    numerator = 2*item["true_positive"]
    return numerator/(numerator+item["false_positive"]+item["false_negative"])


def assessment(before, after):
    rows = {}
    for record in (before, after):
        data = record["refog_records"]
        keyed = {r["refog"]:r for r in data}
        if len(keyed) != len(data) or len(data) != record["refogs"] or not keyed:
            raise ValueError("Missing or duplicate reference groups")
        rows[len(rows)] = keyed
    if rows[0].keys() != rows[1].keys():
        raise ValueError("Reference groups changed")
    counts = Counter()
    for name, left in rows[0].items():
        right = rows[1][name]
        if left["genes"] != right["genes"]:
            raise ValueError("Reference gene count changed")
        d = f1(right)-f1(left)
        counts["increased" if d > 0 else "decreased" if d < 0 else "unchanged"] += 1
    metrics = ("f_score","precision","recall","exact_refogs")
    delta = {m:after[m]-before[m] for m in metrics}
    return dict(before={m:before[m] for m in metrics}, after={m:after[m] for m in metrics},
                delta=delta, per_group_f1=dict(counts),
                rejected=delta["f_score"] < -0.5-1e-10)


def evaluate(archive, folder):
    _, original, _, candidates, _ = check_source(archive)
    replay = json.loads((folder/"replay.json").read_text())
    if replay["merges"] != MERGES or replay["candidates"] != digest(candidates):
        raise ValueError("Changed candidate inputs")
    old, new = (root/"orthohmm_phylogeny" for root in (original,folder))
    check_result(*(json.loads((d/"reconciliation_summary.json").read_text()) for d in (new,old)))
    products = {k:digest(old/k)==digest(new/k) for k in PRODUCTS}
    if products != replay["same_as_archive"]:
        raise ValueError("Unexpected product comparison")
    before, after = (root/"orthohmm_working_res/orthohmm_edges_clustered.txt" for root in (original,folder))
    for path in (before, after):
        validate_partition(candidates, path)
    ref, trial = (score_orthobench(archive,p) for p in (before,after))
    if trial["details"] != replay["score"]["details"] or trial["official"] != replay["score"]["official"]:
        raise ValueError("Recomputed score does not match replay")
    if ref["details"]["refogs"] != 70:
        raise ValueError("Expected full 70-reference panel")
    trees = [topology(d/"species_tree.rooted.nwk") for d in (old,new)]
    if set.union(*(set(x) for x in trees[0])) != set.union(*(set(x) for x in trees[1])):
        raise ValueError("Species-tree participants changed")
    return dict(same_species_topology=trees[0]==trees[1],
                partitions=[digest(x) for x in (before,after)],
                stage_wall=replay["stage_wall"], same_products=products,
                **assessment(ref["details"],trial["details"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("folder", type=Path)
    args = p.parse_args()
    print(json.dumps(evaluate(args.archive, args.folder),indent=2))
