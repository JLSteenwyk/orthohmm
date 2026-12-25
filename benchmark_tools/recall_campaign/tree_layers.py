"""Recover pre-membership tree outcomes from emitted postorder annotations."""
import argparse
from collections import defaultdict
from itertools import combinations, groupby
import os
import numpy as np

from common import REC, PHY, read, digest, write, timed
from reference import Dataset


def lineage_layers(rows, ids, sp, target, start, root):
    """Encode LCA decisions: 1 speciation, 2 mapping conflict, 3/4 medium/high duplication."""
    children = defaultdict(list)
    root_members = set()
    for row in rows:
        _, node, parent, event, mapping, _, genes, pair, confidence, overlap, conflict, _ = row
        if event == "leaf":
            members = [ids[node]]
            split = False
        else:
            subtrees = children.pop(node)
            if len(subtrees) < 2:
                raise ValueError("Incomplete tree")
            members = [g for subset, _ in subtrees for g in subset]
            if len(members) != 1+genes.count(","):
                raise ValueError("Broken descendant count")
            if pair == "speciation":
                code = 1
            elif pair == "uncertain" and conflict == "true":
                code = 2
            elif pair == "duplication":
                code = 4 if confidence == "high" else 3
            else:
                raise ValueError("Unknown event")
            split = (mapping == "S0000" and int(overlap) > 0) or any(s for _, s in subtrees)
            if not split:
                root[members] = root[members[0]]
            for (a, _), (b, _) in combinations(subtrees, 2):
                for x in a:
                    for y in b:
                        if sp[x] != sp[y]:
                            target[start] = ((x*len(sp)+y) if x < y else (y*len(sp)+x))*8 + code
                            start += 1
        if parent:
            children[parent].append((members, split))
        else:
            root_members.update(members)
    if children or len(root_members) != len(members):
        raise ValueError("Unclosed tree")
    return start, root_members


def reconstruct(data, cand, phy, native):
    path = data.out / PHY
    summary = read(path / "reconciliation_summary.json")
    nodes = path / "orthohmm_reconciliation_nodes.tsv"
    sizes = np.bincount(cand)
    root = np.arange(len(cand), dtype=np.int64)
    ambiguous = np.zeros(len(sizes), bool)
    calls = np.empty(int((sizes * (sizes-1)).sum()//2), np.int64)
    k = 0
    with nodes.open() as f:
        header = next(f).split()
        if len(header) != 12 or header[7] != "pair_event":
            raise ValueError("Node columns")
        rows = (r.rstrip("\n").split("\t") for r in f)
        for name, rows in groupby(rows, key=lambda row: row[0]):
            i = int(name.removeprefix("Family"))
            if ambiguous[i]:
                raise ValueError("Noncontiguous family")
            k, members = lineage_layers(rows, data.ids, data.sp, calls, k, root)
            if sizes[i] != len(members) or not (cand[list(members)] == i).all():
                raise ValueError("Wrong family assignment")
            ambiguous[i] = True
    if int(ambiguous.sum()) != summary["reconciled_families"]:
        raise ValueError("Missing trees")
    skip = ~ambiguous[cand]
    root[skip] = len(cand) + cand[skip]
    _, root = np.unique(root, return_inverse=True)
    bypass = defaultdict(list)
    for g in np.flatnonzero(skip & (sizes[cand] > 1)).tolist():
        bypass[cand[g]].append(g)
    for group in bypass.values():
        for x, y in combinations(group, 2):
            if data.sp[x] != data.sp[y]:
                calls[k] = (x * data.n + y)*8 + 5
                k += 1
    calls = calls[:k]
    calls.sort()
    keys, codes = np.divmod(calls, 8)
    if (keys[1:] == keys[:-1]).any():
        raise ValueError("Repeated LCA")
    a, b = np.divmod(keys, data.n)
    accepted = (codes <= 2) | (codes == 5)
    retained = accepted & (phy[a] == phy[b])
    if not np.array_equal(keys[retained], native):
        raise ValueError("Reconstructed final pairs differ")
    ind = np.argsort(phy)
    if np.any((np.diff(phy[ind]) == 0) & (np.diff(root[ind]) != 0)):
        raise ValueError("Final group crosses a root split")
    manifest = read(path / "provenance_manifest.json")
    audit = manifest["membership_reconciliation"]
    if int(accepted.sum()-retained.sum()) != audit["ortholog_pairs_removed"] or (
            int(phy.max()-root.max()) != audit["root_hogs_added"]):
        raise ValueError("Satellite constraint counts disagree")
    return dict(keys=keys, codes=codes.astype(np.int8), root=root.astype(np.int32),
                ambiguous=ambiguous, postroot=accepted & (root[a] == root[b]), retained=retained)


def main(dataset, dest):
    dest.mkdir(parents=True)
    clock = {}
    with timed(clock, "load"):
        d = Dataset(dataset)
        base = REC / f"results/R002-{dataset}"
        if digest(base / "pairs.npy") != read(base / "verified.json")["pair_keys_sha"]:
            raise ValueError("Missing verified pairs")
        native = np.load(base / "pairs.npy")
        cand, phy = d.groups("candidate"), d.groups("phy")
    with timed(clock, "reconstruct"):
        v = reconstruct(d, cand, phy, native)
        np.savez(dest / "layers.npz", **v)
    info = dict(dataset=dataset, native=len(native), job=os.environ["SLURM_JOB_ID"], clock=clock,
                sha=digest(dest / "layers.npz"), code=digest(__file__),
                node_sha=digest(d.out / PHY / "orthohmm_reconciliation_nodes.tsv"),
                events=np.bincount(v["codes"]).tolist())
    write(dest / "verified.json", info)
    print(info)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=["ob", "three", "qfo"])
    p.add_argument("run")
    args = p.parse_args()
    main(args.dataset, REC / "results" / args.run)
