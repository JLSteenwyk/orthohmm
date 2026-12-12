"""Rebuild Hieranoid predictions from the daughter labels in InParanoid SQL tables."""

import argparse
from collections import defaultdict
from contextlib import nullcontext
import csv
from hashlib import sha256
import json
from pathlib import Path

from Bio import Phylo

from benchmark_tools.hieranoid_benchmark_outputs import resolved_nodes
from benchmark_tools.orthofinder_to_pairwise import _accession


def check_pairs(stream, sides, owners, group):
    """The raw QfO projection is contiguous by group, before global sort and dedup."""
    a, b = ([_accession(owners[token][1]) for token in side] for side in sides)
    expected = {f"{min(x, y)}\t{max(x, y)}\n" for x in a for y in b}
    if len(expected) != len(a) * len(b):
        raise ValueError(f"Nonunique accession pairs in {group}")
    while expected:
        line = next(stream, None)
        if line not in expected:
            raise ValueError(f"Missing, duplicate or incorrect raw LCA pair in {group}: {line!r}")
        expected.remove(line)


def audit(work, raw_pairs=None):
    tree = Phylo.read(work / "guide.nwk", "newick")
    owners = {}
    active = defaultdict(dict)
    with (work / "protein_ids.tsv").open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            taxon, token = row["species"], row["staged_id"]
            if token in owners:
                raise ValueError(f"Repeated staged ID: {token}")
            owners[token] = taxon, row["original_id"]
            active[taxon][token] = (token,)
    if set(active) != {leaf.name for leaf in tree.get_terminals()}:
        raise ValueError("Guide and staged proteome sets differ")

    digest = sha256()
    n_nodes = rows = predictions = aliases = links = 0
    nodes = work / "native/mkad/nodes"
    with (raw_pairs.open() if raw_pairs is not None else nullcontext()) as pairs:
        for node, groups, references in resolved_nodes(tree, nodes, owners):
            daughters = {child.name for child in node.clades}
            if len(daughters) != 2 or not daughters <= active.keys() or node.name in active:
                raise ValueError(f"Invalid daughter labels at {node.name}")
            # Retrace each representative through its named daughter, not through
            # the expanded file's aliases. Unused representatives carry forward.
            sql = defaultdict(lambda: defaultdict(list))
            path = nodes / node.name / f"sqltable.{node.name}"
            with path.open("rb") as source:
                for number, line in enumerate(source, 1):
                    group, _, label, _, token, *_ = line.decode().rstrip("\r\n").split("\t")
                    child = label.removesuffix(".fa")
                    if child not in daughters or token not in active[child]:
                        raise ValueError(f"Wrong daughter or reused token {token} at {path}:{number}")
                    sql[group][child].extend(active[child].pop(token))
                    digest.update(line)
                    rows += 1
            for group, members in groups:
                sides = sql.pop(group, {})
                if sides.keys() != daughters:
                    raise ValueError(f"Missing daughter in {node.name}/{group}")
                left, right = sides.values()
                if sorted(left + right) != sorted(members):
                    raise ValueError(f"SQL and expanded assignments differ in {node.name}/{group}")
                active[node.name][group] = tuple(left + right)
                links += len(left) * len(right)
                if pairs is not None:
                    check_pairs(pairs, sides.values(), owners, group)
            if sql:
                raise ValueError(f"Unreported SQL groups in {node.name}")
            for child in daughters:
                unused = active.pop(child)
                if not unused.keys().isdisjoint(active[node.name]):
                    raise ValueError(f"Ambiguous surviving representative in {node.name}")
                active[node.name].update(unused)
            n_nodes += 1
            predictions += len(groups)
            aliases += references
        if pairs is not None and next(pairs, None) is not None:
            raise ValueError("Extra raw pairs after the final LCA group")
    if set(active) != {tree.root.name} or sum(map(len, active[tree.root.name].values())) != len(owners):
        raise ValueError("Hierarchy does not conserve the input protein inventory")
    return dict(proteins=len(owners), nodes=n_nodes, sql_rows=rows, groups=predictions,
                descendant_aliases=aliases, postorder_sql_sha256=digest.hexdigest(),
                raw_pairs_verified=links if raw_pairs is not None else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--raw-pairs", type=Path, help="QfO native.tsv before sorting or filtering")
    args = parser.parse_args()
    print(json.dumps(audit(args.work, args.raw_pairs), indent=2, sort_keys=True))
