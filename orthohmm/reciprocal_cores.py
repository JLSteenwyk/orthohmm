"""Resolve a subset of mixed sequence families with repeated, independent copy evidence."""
import numpy as np
from numba import njit

from .recovery_evidence import _find


@njit(cache=True)
def _components(groups, sp, hits):
    head = np.arange(len(groups), dtype=np.int32)
    counts = np.ones(len(groups), np.int32)
    for q in range(len(groups)):
        for i in range(hits.offsets[q], hits.offsets[q + 1]):
            t = hits.target[i]
            if t <= q or groups[q] != groups[t] or sp[q] == sp[t]:
                continue
            j = _find(sp, hits, t, sp[q])
            if j < 0 or hits.target[j] != q:
                continue
            gap = 1. - max(hits.runner_up[i] / hits.score[i], hits.runner_up[j] / hits.score[j])
            if gap < .15:
                continue
            a, b = q, t
            while a != head[a]:
                a = head[a]
            while b != head[b]:
                b = head[b]
            if a == b:
                continue
            if counts[a] < counts[b] or (counts[a] == counts[b] and b < a):
                a, b = b, a
            head[b] = a
            counts[a] += counts[b]
    for i in range(len(head)):
        while head[i] != head[head[i]]:
            head[i] = head[head[i]]
    return head


@njit(cache=True)
def _assign(groups, sp, hits, components, anchor, separate):
    n = len(groups)
    affected = np.zeros(n, np.bool_)
    for i in range(n):
        if separate[i]:
            affected[groups[i]] = True
    result = groups.copy()
    for i in range(n):
        if not affected[groups[i]]:
            continue
        main = anchor[i]
        if separate[components[i]] or components[i] == main:
            result[i] = components[i] + n
            continue
        # Prefer a direct match to any core in another species; absence of
        # such evidence leaves the gene with the most widely sampled core.
        result[i] = main + n
        best = 0.
        for j in range(hits.offsets[i], hits.offsets[i + 1]):
            t = hits.target[j]
            if groups[t] != groups[i] or sp[t] == sp[i]:
                continue
            c = components[t]
            if (separate[c] or c == main) and hits.score[j] > best:
                best = hits.score[j]
                result[i] = c + n
    return result


def separate_cores(groups, sp, hits):
    """Require overlap in ten taxa and at least half of the smaller taxon set."""
    n = len(groups)
    width = int(sp.max(initial=0)) + 1
    if width < 10 or np.bincount(groups).max(initial=0) < 20:
        return groups
    comp = _components(groups, sp, hits)
    ids = np.unique(comp.astype(np.int64) * width + sp)
    parent, species = np.divmod(ids, width)
    taxa = np.bincount(parent, minlength=n)
    sizes = np.bincount(comp, minlength=n)
    major = np.full(n, -1, np.int32)
    labels = np.flatnonzero(taxa >= 10)
    order = labels[np.lexsort((labels, -sizes[labels], -taxa[labels], groups[labels]))]
    _, i = np.unique(groups[order], return_index=True)
    major[groups[order[i]]] = order[i]
    anchor = major[groups]
    match = anchor[parent].astype(np.int64) * width + species
    both = (ids != match) & np.isin(match, ids)
    shared = np.bincount(parent[both], minlength=n)
    separate = (shared >= 10) & (2 * shared >= taxa)
    return _assign(groups, sp, hits, comp, anchor, separate)
