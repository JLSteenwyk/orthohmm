"""Recompute within-source pair calls for small simulations with or without satellite proposals."""
from collections import defaultdict
from itertools import combinations, groupby
import numpy as np

from common import PHY, read
from reference import contains
from tree_layers import lineage_layers


def emitted(keys, codes, groups, filtered):
    x, y = np.divmod(keys, len(groups))
    same = groups[x] == groups[y]
    accepted = (codes <= 2) | (codes == 5)
    keep = accepted & same if filtered else accepted
    return keys[keep], accepted & ~same


def audit(out, ids, sp, candidate, groups, native, truth):
    path = out / PHY
    sizes = np.bincount(candidate)
    n = len(ids)
    calls = np.empty(int(np.dot(sizes, sizes-1)//2), np.int64)
    ambiguous = np.zeros(len(sizes), bool)
    roots = np.arange(n, dtype=np.int64)
    k = 0
    with (path / "orthohmm_reconciliation_nodes.tsv").open() as f:
        header = next(f).split()
        if len(header) != 12 or header[7] != "pair_event":
            raise ValueError("Unknown event schema")
        source = (r.rstrip("\n").split("\t") for r in f)
        for family, rows in groupby(source, key=lambda row: row[0]):
            i = int(family.removeprefix("Family"))
            k, members = lineage_layers(rows, ids, sp, calls, k, roots)
            if ambiguous[i] or sizes[i] != len(members) or np.any(candidate[list(members)] != i):
                raise ValueError("Unverified family")
            ambiguous[i] = True
    if int(ambiguous.sum()) != read(path / "reconciliation_summary.json")["reconciled_families"]:
        raise ValueError("Missing trees")
    bypass = defaultdict(list)
    for x in np.flatnonzero(~ambiguous[candidate]).tolist():
        bypass[candidate[x]].append(x)
        roots[x] = n + candidate[x]
    for group in bypass.values():
        for x, y in combinations(group, 2):
            if sp[x] != sp[y]:
                calls[k] = (x*n + y)*8 + 5
                k += 1
    keys, codes = np.divmod(np.sort(calls[:k]), 8)
    if np.any(np.diff(keys) <= 0):
        raise ValueError("Repeated LCA")
    info = read(path / "provenance_manifest.json")["membership_reconciliation"]
    predicted, cross = emitted(keys, codes, groups, info is not None)
    first, second = np.divmod(native, n)
    local = candidate[first] == candidate[second]
    if not np.array_equal(predicted, native[local]):
        raise ValueError("Produced pairs do not match event stream")
    if np.any(~local & (groups[first] != groups[second])):
        raise ValueError("Unsupported recovery between final groups")
    if info is not None and int(cross.sum()) != info["ortholog_pairs_removed"]:
        raise ValueError("Different removal count")
    x, y = np.divmod(keys[cross], n)
    root = roots[x] != roots[y]
    positive = contains(truth, keys[cross])
    return dict(filtered=int(info is not None), native=len(native), within_source=int(local.sum()),
                crossing=int(cross.sum()), root_tp=int((root & positive).sum()),
                root_fp=int((root & ~positive).sum()), satellite_tp=int((~root & positive).sum()),
                satellite_fp=int((~root & ~positive).sum()), uncertain=int(np.sum(codes[cross] == 2)))
