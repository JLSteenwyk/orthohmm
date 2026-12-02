"""Validate Hieranoid node groups and restore the original benchmark IDs."""

import argparse
import csv
from pathlib import Path

from Bio import Phylo


def group_rows(path, owners, taxa):
    seen_groups = set()
    with path.open() as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            name, separator, members = line.strip().partition(":")
            ids = members.split(",")
            if not (name and separator) or name in seen_groups or len(ids) != len(set(ids)):
                raise ValueError(f"Malformed or duplicate group in {path}:{number}")
            if any(owners.get(protein, (None,))[0] not in taxa for protein in ids):
                raise ValueError(f"Unmapped or out-of-clade member in {path}:{number}")
            seen_groups.add(name)
            yield name, ids
    if not seen_groups:
        raise ValueError(f"No Hieranoid groups in {path}")


def convert(work):
    with (work / "protein_ids.tsv").open(newline="") as handle:
        owners = {
            row["staged_id"]: (row["species"], row["original_id"])
            for row in csv.DictReader(handle, delimiter="\t")
        }
    tree = Phylo.read(work / "guide.nwk", "newick")
    nodes = work / "native/mkad/nodes"
    left, right = (
        {leaf.name for leaf in child.get_terminals()} for child in tree.root.clades
    )
    mixed_root = 0
    with (work / "orthogroups.partial.txt").open("x") as output:
        for node in tree.get_nonterminals():
            taxa = {leaf.name for leaf in node.get_terminals()}
            groups = nodes / node.name / f"{node.name}.expandedGroups.txt"
            count = 0
            for name, ids in group_rows(groups, owners, taxa):
                count += 1
                if node is tree.root:
                    species = {owners[protein][0] for protein in ids}
                    mixed_root += bool(species & left and species & right)
                    restored = " ".join(owners[protein][1] for protein in ids)
                    output.write(f"{name}: {restored}\n")
            print(f"{node.name}\t{len(taxa)}\t{count}")
    if not mixed_root:
        raise ValueError("No groups spanning both sides of the guide-tree root")
    (work / "orthogroups.partial.txt").rename(work / "orthogroups.txt")
    print(f"root_cross_species_groups\t{mixed_root}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    convert(parser.parse_args().work)
