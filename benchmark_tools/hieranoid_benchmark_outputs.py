"""Validate Hieranoid node groups and restore the original benchmark IDs."""

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import re

from Bio import Phylo


def native_rows(path):
    seen_groups = set()
    with path.open() as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            name, separator, members = line.strip().partition(":")
            ids = members.split(",")
            if not (name and separator) or name in seen_groups or len(ids) != len(set(ids)):
                raise ValueError(f"Malformed or duplicate group in {path}:{number}")
            seen_groups.add(name)
            yield number, name, ids
    if not seen_groups:
        raise ValueError(f"No Hieranoid groups in {path}")


def group_rows(path, owners, taxa):
    for number, name, ids in native_rows(path):
        if any(owners.get(protein, (None,))[0] not in taxa for protein in ids):
            raise ValueError(f"Unmapped or out-of-clade member in {path}:{number}")
        yield name, ids


def check_search_ids(node, folder):
    """Both daughter FASTAs feed one native sequence hash in pass two."""
    seen = set()
    for child in node.clades:
        path = folder / f"{child.name}.fa"
        before = len(seen)
        with path.open("rb") as stream:
            for line in stream:
                if line.startswith(b">"):
                    token = line.split(maxsplit=1)[0][1:]
                    if not token or token in seen:
                        raise ValueError(f"Missing or duplicate search ID {token!r} at {path}")
                    seen.add(token)
        if len(seen) == before:
            raise ValueError(f"No search IDs in {path}")


def resolved_nodes(tree, nodes, owners, allow_incomplete=False, excluded=()):
    """Resolve residual group IDs in expanded files using strict descendants only."""
    index = defaultdict(list)
    completed = set()
    for node in tree.get_nonterminals(order="postorder"):
        path = nodes / node.name / f"{node.name}.expandedGroups.txt"
        if allow_incomplete and (node.name in excluded or not path.is_file()):
            continue
        descendants = {child.name for child in node.get_nonterminals() if child is not node}
        if not descendants <= completed:
            raise ValueError(f"Missing native descendant output for {node.name}")
        taxa = {leaf.name for leaf in node.get_terminals()}
        groups = []
        aliases = 0
        for number, name, tokens in native_rows(path):
            members = []
            for token in tokens:
                if token in owners:
                    members.append(token)
                else:
                    candidates = [ids for origin, ids in index.get(token, ()) if origin in descendants]
                    if len(candidates) != 1:
                        raise ValueError(f"Missing or ambiguous descendant group {token} in {path}:{number}")
                    members.extend(candidates[0])
                    aliases += 1
            if len(set(members)) != len(members) or any(owners[m][0] not in taxa for m in members):
                raise ValueError(f"Duplicate or out-of-clade member after expansion in {path}:{number}")
            ids = tuple(members)
            index[name].append((node.name, ids))
            groups.append((name, ids))
        completed.add(node.name)
        yield node, groups, aliases


def check_search_passes(work, tree, workers):
    """Require both passes of all four comparisons for each newly computed node."""
    if workers < 1:
        raise ValueError("Invalid worker count")
    expected = Counter()
    todo = work / "remaining-nodes.txt"
    nodes = {node.name: node for node in tree.get_nonterminals()}
    names = todo.read_text().splitlines() if todo.exists() else nodes.keys()
    for name in names:
        for query in nodes[name].clades:
            for target in nodes[name].clades:
                for step in ("1", "2"):
                    expected[step, query.name, target.name] += workers
    observed = Counter()
    pattern = re.compile(r"([12])\.Pass\tblast\t(\S+)\.fa \(\d+\) - (\S+)\.fa \(\d+\):")
    with (work / "native/mkad/log/mkad.benchmark.times").open() as stream:
        for line in stream:
            match = pattern.match(line)
            if match:
                observed[match.groups()] += 1
    if observed != expected:
        raise ValueError(f"Incomplete search passes: missing {expected - observed}, extra {observed - expected}")
    with (work / "native.log").open("rb") as stream:
        if any(b"FATAL ERROR" in line or b"Segmentation fault" in line for line in stream):
            raise ValueError("Fatal error in native search log")
    return sum(observed.values())


def convert(work, workers=None):
    with (work / "protein_ids.tsv").open(newline="") as handle:
        owners = {
            row["staged_id"]: (row["species"], row["original_id"])
            for row in csv.DictReader(handle, delimiter="\t")
        }
    tree = Phylo.read(work / "guide.nwk", "newick")
    if workers is not None:
        print(f"verified_search_passes\t{check_search_passes(work, tree, workers)}")
    nodes = work / "native/mkad/nodes"
    left, right = (
        {leaf.name for leaf in child.get_terminals()} for child in tree.root.clades
    )
    mixed_root = 0
    with (work / "orthogroups.partial.txt").open("x") as output:
        for node, groups, aliases in resolved_nodes(tree, nodes, owners):
            check_search_ids(node, nodes / node.name)
            if node is tree.root:
                for name, ids in groups:
                    species = {owners[protein][0] for protein in ids}
                    mixed_root += bool(species & left and species & right)
                    restored = " ".join(owners[protein][1] for protein in ids)
                    output.write(f"{name}: {restored}\n")
            print(f"{node.name}\t{len(node.get_terminals())}\t{len(groups)}\t{aliases}")
    if not mixed_root:
        raise ValueError("No groups spanning both sides of the guide-tree root")
    (work / "orthogroups.partial.txt").rename(work / "orthogroups.txt")
    print(f"root_cross_species_groups\t{mixed_root}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--workers", type=int)
    args = parser.parse_args()
    convert(args.work, args.workers)
