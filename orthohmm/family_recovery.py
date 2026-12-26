"""Recover complementary fragments without undoing phylogenetic family splits."""
from dataclasses import dataclass

import numpy as np
from numba import njit

from . import recovery_evidence as evidence


def partition(clusters, n):
    """Index a complete, disjoint partition (including isolated copies)."""
    labels = np.full(n, -1, np.int32)
    total = 0
    for i, members in enumerate(clusters):
        if not len(members):
            raise ValueError("Empty gene family")
        labels[members] = i
        total += len(members)
    if total != n or np.any(labels < 0):
        raise ValueError("Expected exactly one family per gene")
    return labels


def composition(groups, sp):
    width = int(sp.max(initial=0)) + 1
    size = np.bincount(groups)
    masks = np.zeros((len(size), (width + 63) // 64), np.uint64)
    unique = np.unique(groups.astype(np.int64) * width + sp)
    labels, species = np.divmod(unique, width)
    richness = np.bincount(labels, minlength=len(size))
    bits = np.uint64(1) << (species % 64).astype(np.uint64)
    np.bitwise_or.at(masks, (labels, species // 64), bits)
    return size, richness, masks


def representatives(groups, sp, lengths):
    """Up to three members nearest the upper median length, ties by gene ID."""
    size, richness, masks = composition(groups, sp)
    indices = np.flatnonzero((size[groups] > 1) & (richness[groups] <= sp.max(initial=0)))
    ordered = indices[np.lexsort((indices, lengths[indices], groups[indices]))]
    _, start, count = np.unique(groups[ordered], return_index=True, return_counts=True)
    center = lengths[ordered[start + count // 2]]
    distance = np.abs(lengths[ordered] - np.repeat(center, count))
    order = ordered[np.lexsort((ordered, distance, groups[ordered]))]
    genes = order[np.arange(len(order)) - np.repeat(start, count) < 3].astype(np.int32)
    return genes, masks[groups[genes]]


@njit(cache=True)
def _unite(a, b, sizes, masks):
    """Recheck disjoint taxon occupancy at every union, including transitive ones."""
    roots = np.arange(len(sizes), dtype=np.int32)
    for i in range(len(a)):
        left, right = a[i], b[i]
        while roots[left] != left:
            left = roots[left]
        while roots[right] != right:
            right = roots[right]
        if left == right or sizes[left] + sizes[right] > 200:
            continue
        if np.any(masks[left] & masks[right]):
            continue
        if sizes[left] < sizes[right] or (sizes[left] == sizes[right] and right < left):
            left, right = right, left
        masks[left] |= masks[right]
        sizes[left] += sizes[right]
        roots[right] = left
    for i in range(len(roots)):
        while roots[i] != roots[roots[i]]:
            roots[i] = roots[roots[i]]
    return roots


def _support(groups, leaders):
    """Keep cross-candidate votes, without retaining all hits during tree inference."""
    edges = []
    for start in range(0, len(groups), 16384):
        end = min(start + 16384, len(groups))
        offsets = leaders.offsets[start:end + 1]
        rows = slice(offsets[0], offsets[-1])
        q = np.repeat(np.arange(start, end, dtype=np.int32), np.diff(offsets))
        t = leaders.target[rows]
        strong = (groups[q] != groups[t]) & (leaders.runner_up[rows] <= .85 * leaders.score[rows])
        edges.append(np.stack((q[strong], t[strong])))
    return np.concatenate(edges, axis=1) if edges else np.empty((2, 0), np.int32)


def _guard_duplicates(groups, sp, new, sizes, richness, votes):
    """Reject a weak bridge between two or more internally duplicated roots."""
    # Intact sources are disjoint in species, so their taxon counts add.
    dest = np.empty(len(sizes), np.int32)
    dest[groups] = new
    duplicated = np.bincount(dest[sizes > richness], minlength=len(sizes))
    risky = duplicated >= 2
    if not risky.any():
        return
    present = sizes > 0
    taxa = np.bincount(dest[present], weights=richness[present], minlength=len(sizes))
    q, t = votes
    q = q[risky[new[q]] & (new[q] == new[t])]
    count = np.bincount(new[q], minlength=len(sizes))
    width = int(sp.max()) + 1
    keys = np.unique(new[q].astype(np.int64) * width + sp[q])
    represented = np.bincount(keys // width, minlength=len(sizes))
    weak = risky & (count < taxa) & (2 * represented < taxa)
    revert = weak[new]
    new[revert] = groups[revert]


def _join(groups, sp, links, lengths, intact, phy, votes):
    sizes, richness, masks = composition(groups, sp)
    x, y = links.left, links.right
    eligible = intact[x] & intact[y] & (links.gap >= .15)
    small, large = np.minimum(lengths[x], lengths[y]), np.maximum(lengths[x], lengths[y])
    eligible &= small >= (.75 if phy else .5) * large
    if not phy:
        eligible &= links.copy_margin >= 0.
    idx = np.flatnonzero(eligible)
    if not len(idx):
        return groups.copy()
    u, v = groups[x[idx]], groups[y[idx]]
    keys = np.minimum(u, v).astype(np.int64) * len(sizes) + np.maximum(u, v)
    order = np.argsort(keys, kind="stable")
    pairs, start = np.unique(keys[order], return_index=True)
    a, b = np.divmod(pairs, len(sizes))
    rows = idx[order]
    weight = links.score[rows] * (1. + links.gap[rows]) * (1. + links.reciprocal[rows])
    strength = np.add.reduceat(weight, start) / np.sqrt(sizes[a] * sizes[b])
    if not phy:
        keep = sizes[a] + sizes[b] <= 3 * (richness[a] + richness[b])
        a, b, strength = a[keep], b[keep], strength[keep]
    order = np.lexsort((b, a, -strength))
    merge = _unite
    if len(order) <= 4096 and len(sizes) <= 2**17:
        merge = getattr(merge, "py_func", merge)
    new = merge(a[order], b[order], sizes.copy() if phy else sizes, masks)[groups]
    if phy:
        _guard_duplicates(groups, sp, new, sizes, richness, votes)
    return new


@njit(cache=True)
def _single_copy(sp, x, y, order, dense):
    # x,y are lexicographically sorted, so adjacency can be queried without
    # allocating a gene x species table. Keep a linked list per component.
    head = np.arange(len(sp), dtype=np.int32)
    tail = head.copy()
    smallest = head.copy()
    size = np.ones(len(sp), np.int32)
    nxt = np.full(len(sp), -1, np.int32)
    keys = x.astype(np.int64) * len(sp) + y
    for i in order:
        a, b = head[x[i]], head[y[i]]
        if a == b:
            continue
        support = 0
        overlap = False
        p = a
        while p >= 0 and not overlap:
            q = b
            while q >= 0:
                if sp[p] == sp[q]:
                    overlap = True
                    break
                if dense:
                    key = np.int64(min(p, q)) * len(sp) + max(p, q)
                    k = np.searchsorted(keys, key)
                    if k < len(keys) and keys[k] == key:
                        support += 1
                q = nxt[q]
            p = nxt[p]
        if overlap or (dense and 2 * support < np.int64(size[a]) * size[b]):
            continue
        if size[a] < size[b] or (size[a] == size[b] and a > b):
            a, b = b, a
        p = b
        while p >= 0:
            head[p] = a
            p = nxt[p]
        nxt[tail[a]] = b
        tail[a] = tail[b]
        size[a] += size[b]
        smallest[a] = min(smallest[a], smallest[b])
    return smallest[head], size[head] > 1


def _copies(sp, isolated, phy):
    x, y, rows = isolated
    score, gap, margin, agreement, conflict = rows.T
    priority = score * (1 + gap) * (1 + np.log1p(agreement)) / (1 + conflict)
    if phy:
        use = (score >= 1.) & (gap >= .05) & (margin >= 0.)
        x, y, priority = x[use], y[use], priority[use]
    order = np.lexsort((y, x))
    # Each component contains at most one gene per species. Bound the
    # pairwise work before skipping JIT startup on a small set of edges.
    merge = _single_copy
    if len(order) * (int(sp.max(initial=0)) + 1)**2 <= 2**20:
        merge = getattr(merge, "py_func", merge)
    return merge(sp, x[order], y[order], np.argsort(-priority[order], kind="stable"), phy)


@dataclass
class RecoveryPlan:
    species: np.ndarray
    candidates: np.ndarray
    lengths: np.ndarray
    links: evidence.Links
    copies: tuple
    phylogenetic: bool
    votes: np.ndarray

    @classmethod
    def prepare(cls, sp, previous, candidates, lengths, leaders, *, phylogenetic):
        size, _, masks = composition(candidates, sp)
        links, copies = evidence.collect(sp, leaders, candidates, previous, size, masks)
        votes = _support(candidates, leaders) if phylogenetic else np.empty((2, 0), np.int32)
        return cls(sp, candidates, lengths, links, copies, phylogenetic, votes)

    def recover(self, groups):
        """Only combine whole candidates, never pieces separated by a tree."""
        size = np.bincount(self.candidates)
        result_size = np.bincount(groups)
        parent = np.empty(len(result_size), np.int32)
        parent[groups] = self.candidates
        if np.any(parent[groups] != self.candidates):
            raise ValueError("Reconciliation crossed candidate families")
        intact = size[self.candidates] == result_size[groups]
        new = _join(groups, self.species, self.links, self.lengths, intact, self.phylogenetic, self.votes)
        roots, active = _copies(self.species, self.copies, self.phylogenetic)
        new[active] = groups[roots[active]]
        return new, active


def members(labels):
    """Yield families in stable label order, preserving gene index order within."""
    order = np.argsort(labels, kind="stable")
    count = np.bincount(labels)
    start = 0
    for i in np.flatnonzero(count):
        stop = start + count[i]
        yield order[start:stop]
        start = stop
