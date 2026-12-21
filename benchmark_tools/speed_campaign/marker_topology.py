"""Separate marker alignment and species-tree split changes from rooting."""
import argparse
import json
from pathlib import Path
from statistics import median

from Bio import Phylo
from canonical_alignment import alignment_hash, check_alignment, digest, phy, read, topology
from panel_check import family_files


def split(clade, taxa):
    sides = (frozenset(clade), frozenset(taxa-clade))
    return min(sides, key=lambda group: (len(group), sorted(group)))


def supports(raw, clades, taxa):
    labels = {f"s{i:08d}": name for i, name in enumerate(sorted(taxa))}
    tree = Phylo.read(raw, "newick")
    tips = [leaf.name for leaf in tree.get_terminals()]
    if len(tips) != len(labels) or set(tips) != set(labels):
        raise ValueError("Raw tree participants differ")
    values = {}
    for node in tree.get_nonterminals():
        if node == tree.root:
            continue
        edge = split({labels[t.name] for t in node.get_terminals()}, taxa)
        if edge in values or node.confidence is None or not 0 <= node.confidence <= 1:
            raise ValueError("Expected unique FastTree splits and support fractions")
        values[edge] = node.confidence
    if values.keys() != {split(c, taxa) for c in clades if 1 < len(c) < len(taxa)-1}:
        raise ValueError("Raw and rooted splits disagree")
    return values


def inventory(folder):
    directory = folder/"species_tree_inference"
    matrix = directory/"species_tree_alignment.faa"
    tree = folder/"species_tree.rooted.nwk"
    record = read(directory/"checkpoint.json")
    if (record["status"] != "complete" or digest(tree) != record["species_tree_sha256"]
            or digest(matrix) != record["supermatrix_sha256"]):
        raise ValueError("Unverified tree or matrix")
    ids = record["selected_family_ids"]
    family_files(directory, len(ids), False)
    inputs, alignments = {}, {}
    for name in ids:
        source = directory/"candidate_fastas"/(name+".faa")
        aligned = directory/"alignments"/source.name
        check_alignment(phy._read_fasta(source), aligned)
        inputs[name] = digest(source)
        alignments[name] = alignment_hash(aligned)
    if not ids or len(inputs) != len(ids):
        raise ValueError("Empty or repeated family list")
    clades = topology(tree)
    taxa = set().union(*clades)
    sequences = phy._read_fasta(matrix)
    if set(sequences) != {f"s{i:08d}" for i in range(len(taxa))}:
        raise ValueError("Wrong matrix taxa")
    width, = {len(s) for s in sequences.values()}
    residues = {key: seq.upper().replace("-", "") for key, seq in sequences.items()}
    raw = directory/"species_tree.raw.nwk"
    return (dict(taxa=taxa, inputs=inputs, residues=residues,
                 selection=[record[k] for k in ("selected_family_ids", "placement_family_ids",
                                                "minimum_core_taxa")]),
            alignments, clades, supports(raw, clades, taxa),
            dict(width=width, raw=digest(raw), rooted=digest(tree), matrix=digest(matrix)))


def summary(data, keys):
    values = [data[k] for k in keys]
    return dict(count=len(values), median=median(values) if values else None,
                at_least_095=sum(x >= .95 for x in values))


def compare(control, trial):
    first, a, u, left, base = inventory(control)
    second, b, v, right, other = inventory(trial)
    if first != second:
        raise ValueError("Different marker inputs, taxa or residues")
    for output, current, opposite in ((base, left, right), (other, right, left)):
        output["shared"] = summary(current, current.keys() & opposite.keys())
        output["unique"] = summary(current, current.keys() - opposite.keys())
    return dict(reference=base, trial=other, taxa=len(first["taxa"]), markers=len(a),
                changed_alignments=sum(a[k] != b[k] for k in a),
                rooted_lost=len(u-v), rooted_added=len(v-u))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control", type=Path)
    parser.add_argument("trial", type=Path)
    print(json.dumps(compare(**vars(parser.parse_args())), indent=2, allow_nan=False))
