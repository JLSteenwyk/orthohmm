"""Copy verified, completed Hieranoid nodes into a freshly staged run."""

import argparse
import csv
import filecmp
from hashlib import sha256
from pathlib import Path
import shutil
import sys

from Bio import Phylo

from benchmark_tools.hieranoid_benchmark_outputs import group_rows


def plan(work, previous, report):
    tree = Phylo.read(work / "guide.nwk", "newick")
    nodes = tree.get_nonterminals(order="postorder")
    if previous is None:
        return [node.name for node in nodes]
    for name in ("input.sha256", "guide.nwk", "protein_ids.tsv", "source.commit", "runtime.lock",
                 "runtime-extra.sha256"):
        if not filecmp.cmp(previous / name, work / name, shallow=False):
            raise ValueError(f"Cannot reuse a run with a different {name}")
    with (work / "protein_ids.tsv").open(newline="") as stream:
        owners = {r["staged_id"]: (r["species"], r["original_id"])
                  for r in csv.DictReader(stream, delimiter="\t")}
    src = previous / "native/mkad"
    dst = work / "native/mkad"
    (dst / "nodes").mkdir(exist_ok=True)
    (dst / "consensus").mkdir(exist_ok=True)
    completed = set()

    def digest_for(path):
        digest = sha256()
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
        return digest.hexdigest()

    def copy(source, dest):
        source, dest = Path(source), Path(dest)
        if source.is_symlink():
            raise ValueError(f"Unexpected symlink in copied output: {source}")
        shutil.copy2(source, dest)
        digest = digest_for(source)
        if digest != digest_for(dest):
            raise ValueError(f"Changed node output: {source}")
        report.write(f"{digest}\t{source.relative_to(src)}\n")

    for node in nodes:
        name = node.name
        folder = src / "nodes" / name
        expanded = folder / f"{name}.expandedGroups.txt"
        if not expanded.is_file():
            continue
        if any(child.name not in completed for child in node.clades if not child.is_terminal()):
            raise ValueError(f"Completed node {name} lacks a completed descendant")
        outputs = [expanded, *(folder / f"{name}.{suffix}.txt" for suffix in ("groups", "mappings", "OGTree")),
                   folder / f"sqltable.{name}"]
        if any(not p.is_file() or not p.stat().st_size for p in outputs):
            raise ValueError(f"Completed node {name} lacks its native outputs")
        left, right = ({leaf.name for leaf in child.get_terminals()} for child in node.clades)
        count = 0
        for _, members in group_rows(expanded, owners, left | right):
            taxa = {owners[member][0] for member in members}
            count += bool(taxa & left and taxa & right)
        if not count:
            raise ValueError(f"Completed node {name} lacks groups spanning both children")
        shutil.copytree(folder, dst / "nodes" / name, copy_function=copy)
        for child in node.clades:
            if not child.is_terminal():
                for suffix in ("cons.fa", "aln.fa"):
                    consensus = src / "consensus" / f"{child.name}.{suffix}"
                    if consensus.is_file() and consensus.stat().st_size:
                        copy(consensus, dst / "consensus" / consensus.name)
        completed.add(name)
        print(f"Reused {name}: {count} groups spanning both children", file=sys.stderr)
    return [node.name for node in nodes if node.name not in completed]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("previous", nargs="?", type=Path)
    args = parser.parse_args()
    if args.previous:
        with (args.work / "resumed-nodes.sha256.tsv").open("x") as stream:
            nodes = plan(args.work, args.previous, stream)
    else:
        nodes = plan(args.work, None, None)
    print("\n".join(nodes))
