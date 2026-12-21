"""Verify a fresh OrthoBench phylogeny replay and assess its primary gate."""
import argparse
from collections import Counter
import csv
from itertools import zip_longest
import json
from pathlib import Path

from Bio import Phylo
from profile_cli import digest
from replay_orthobench import check_source, check_result, score_orthobench, validate_partition, MERGES, PRODUCTS, phy


def gene_species(source, files):
    species = {}
    for filename in files:
        taxon = phy.canonical_species_name(filename)
        with (source/filename).open() as f:
            for line in f:
                if line.startswith(">"):
                    gene = line[1:].split()[0]
                    if gene in species:
                        raise ValueError("Duplicate gene")
                    species[gene] = taxon
    return species


def pair_rows(folder, species):
    expected = json.loads((folder/"reconciliation_summary.json").read_text())["ortholog_pairs"]
    header = ["gene_a", "species_a", "gene_b", "species_b"]
    last = None
    count = 0
    with (folder/"orthohmm_pairwise_orthologs.tsv").open(newline="") as f, \
            (folder/"orthohmm_pairwise_orthologs_confidence.tsv").open(newline="") as g:
        left, right = (csv.reader(stream, delimiter="\t") for stream in (f, g))
        if next(left, None) != header or next(right, None) != header + ["confidence"]:
            raise ValueError("Wrong pair table header")
        for row, detailed in zip_longest(left, right):
            if (not row or not detailed or len(row) != 4 or row != detailed[:-1]
                    or detailed[-1] not in ("high", "medium")):
                raise ValueError("Pair and confidence tables disagree")
            a, sa, b, sb = row
            if sa == sb or species.get(a) != sa or species.get(b) != sb:
                raise ValueError("Wrong pair participants")
            key = a, b
            if a >= b or (last is not None and key <= last):
                raise ValueError("Unsorted or repeated pair")
            last = key
            count += 1
            yield key, detailed[-1]
    if count != expected or not count:
        raise ValueError("Wrong pair count")


def compare_pairs(before, after, species):
    # Both production tables are sorted by (gene_a, gene_b). Merge without
    # keeping two proteome-wide pair sets in memory.
    left, right = pair_rows(before, species), pair_rows(after, species)
    a, b = next(left, None), next(right, None)
    shared = lost = added = changed = 0
    while a is not None or b is not None:
        if b is None or (a is not None and a[0] < b[0]):
            lost += 1
            a = next(left, None)
        elif a is None or b[0] < a[0]:
            added += 1
            b = next(right, None)
        else:
            shared += 1
            changed += a[1] != b[1]
            a, b = next(left, None), next(right, None)
    return dict(shared=shared, lost=lost, added=added, confidence_changes=changed)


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
    source, original, files, candidates, _ = check_source(archive)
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
                pair_comparison=compare_pairs(old, new, gene_species(source, files)),
                partitions=[digest(x) for x in (before,after)],
                stage_wall=replay["stage_wall"], same_products=products,
                **assessment(ref["details"],trial["details"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("folder", type=Path)
    args = p.parse_args()
    print(json.dumps(evaluate(args.archive, args.folder),indent=2))
