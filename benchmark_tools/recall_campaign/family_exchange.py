"""R913. Route whole blocks using complete products. No labels or thresholds."""
from dataclasses import dataclass
from hashlib import sha256

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

LOCK = "f4b11d9c7528946a3e817445908729a3efedc8149007622aa609def7e7f19240"
GRAINS = ("candidate", "final")
RULES = ("all", "vacant", "unique")


@dataclass
class Product:
    candidate: np.ndarray
    groups: np.ndarray
    pairs: np.ndarray


def fingerprint(x):
    return sha256(np.asarray(x, dtype="<i8")).hexdigest()


def ids(x, n):
    if (not n or x.shape != (n,) or x.dtype.kind not in "iu"
            or x.min() < 0 or x.max() >= n):
        raise ValueError("Invalid membership labels")


def check(x, species):
    n = len(species)
    ids(x.groups, n)
    ids(x.candidate, n)
    k = x.pairs
    if (k.ndim != 1 or k.dtype != np.int64 or np.any(k < 0) or
            np.any(k >= n*n) or np.any(k[1:] <= k[:-1])):
        raise ValueError("Need sorted unique int64 keys")
    a, b = np.divmod(k, n)
    if (np.any(a >= b) or np.any(species[a] == species[b])
            or np.any(x.groups[a] != x.groups[b])):
        raise ValueError("Invalid native call")


def partition(*arrays):
    """Components of a bipartite graph of genes and partition classes."""
    n = len(arrays[0])
    width = n
    right = []
    for labels in arrays:
        ids(labels, n)
        right.append(width + labels.astype(np.int64))
        width += int(labels.max()) + 1
    left = np.tile(np.arange(n), len(arrays))
    graph = coo_matrix((np.ones(len(left), np.uint8), (left, np.concatenate(right))),
                       shape=(width, width))
    _, block = connected_components(graph, directed=False)
    return np.unique(block[:n], return_inverse=True)[1].reshape(-1)


def fracture(a, b):
    """Mark members of any A class assigned to two or more B classes."""
    lo = np.full(len(a), len(a), dtype=np.int64)
    hi = np.full(len(a), -1, dtype=np.int64)
    np.minimum.at(lo, a, b)
    np.maximum.at(hi, a, b)
    return (lo != hi)[a]


def conflicts(add, previous, species):
    """For each new call, is either (gene, other taxon) slot occupied?

    Map arbitrary species codes to a compact alphabet. Sorting the slots
    avoids an array proportional to all genes times all possible taxa.
    """
    n = len(species)
    sp = np.unique(species, return_inverse=True)[1].reshape(-1)
    base = int(sp.max()) + 1

    def slots(keys):
        a, b = np.divmod(keys, n)
        return np.r_[a*base + sp[b], b*base + sp[a]]

    q = slots(add)
    prior = np.isin(q, slots(previous))
    _, index, count = np.unique(q, return_inverse=True, return_counts=True)
    concurrent = count[index.reshape(-1)] > 1
    return tuple(v[:len(add)] | v[len(add):] for v in (prior, concurrent))


def route(a, b, species):
    """Yield (grain, rule, selected groups, selected pairs, routing diagnostics)."""
    n = len(species)
    ids(species, n)
    check(a, species)
    check(b, species)
    extra = np.setdiff1d(b.pairs, a.pairs, assume_unique=True)
    missing = np.setdiff1d(a.pairs, b.pairs, assume_unique=True)
    old, multi = conflicts(extra, a.pairs, species)
    broken = fracture(a.groups, b.groups)
    previous = {}
    for grain in GRAINS:
        labels = [a.groups, b.groups]
        if grain == "candidate":
            labels += [a.candidate, b.candidate]
        block = partition(*labels)
        size = np.bincount(block)
        if not np.all(size > 0):
            raise ValueError("Empty component")
        num = len(size)
        origin = block[extra // n]

        def has(where):
            return np.bincount(where, minlength=num) > 0

        new = has(origin)
        loss = has(block[missing // n])
        split = has(block[broken])
        occupied = has(origin[old])
        many = has(origin[multi])
        accept = new & ~loss & ~split
        fixed = dict(blocks=num, largest=int(size.max()), changed=int(new.sum()),
                     lose=int((new & loss).sum()), split=int((new & split).sum()),
                     both=int((new & loss & split).sum()),
                     occupied=int((accept & occupied).sum()),
                     contested=int((accept & ~occupied & many).sum()),
                     available=len(extra), block_sha=fingerprint(block))
        for rule in RULES:
            if rule == "vacant":
                accept &= ~occupied
            if rule == "unique":
                accept &= ~many
            use = accept[block]
            use_pair = accept[origin]
            if grain == "candidate":
                previous[rule] = use_pair
            elif np.any(previous[rule] & ~use_pair):
                raise ValueError("Coarse policy not contained in final-group policy")
            raw = np.where(use, b.groups.astype(np.int64) + n, a.groups)
            _, dense = np.unique(raw, return_inverse=True)
            final = dense.reshape(-1)
            calls = np.sort(np.r_[a.pairs, extra[use_pair]])
            # Rebuild by direct replacement; merging selected extras alone
            # would not detect an old call lost in an accepted B block.
            direct = np.sort(np.r_[a.pairs[~use[a.pairs//n]], b.pairs[use[b.pairs//n]]])
            if (np.any(fracture(a.groups, final)) or not np.array_equal(direct, calls)
                    or np.any(final[calls//n] != final[calls%n])):
                raise ValueError("Replacement was not lossless")
            # Hash partitions by first member, not arbitrary group numbers.
            first = np.full(len(final), n, dtype=np.int64)
            np.minimum.at(first, final, np.arange(n))
            note = dict(**fixed, blocks_accepted=int(accept.sum()), members=int(use.sum()),
                        added=int(use_pair.sum()), group_sha=fingerprint(first[final]),
                        pair_sha=fingerprint(calls), accepted_sha=fingerprint(np.flatnonzero(use)))
            yield grain, rule, final, calls, note
