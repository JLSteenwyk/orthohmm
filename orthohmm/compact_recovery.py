"""Rank a bounded set of HMM hits without starting a compiler.

The temporary lookup table is gene by species, never gene by gene. Larger
workloads use the sparse implementation in recovery_evidence instead.
"""
import numpy as np

from .recovery_evidence import Leaders, Links


def _check_scores(n, query, target, score):
    # Check in pair order but keep the original order for breaking ties.
    key = query.astype(np.int64)
    key *= n
    key += target
    order = np.argsort(key, kind="stable")
    pairs = key[order]
    repeats = np.flatnonzero(pairs[:-1] == pairs[1:])
    if np.any(score[order[repeats]] != score[order[repeats + 1]]):
        raise ValueError("Inconsistent score for repeated HMM hit")


def ranked(sp, batches):
    width = int(sp.max()) + 1
    for x, y, weight in batches:
        if (x.ndim != 1 or x.shape != y.shape or x.shape != weight.shape
                or (len(x) and (x.dtype.kind not in "iu" or y.dtype.kind not in "iu"))
                or max(x.max(initial=0), y.max(initial=0)) >= len(sp)
                or min(x.min(initial=0), y.min(initial=0)) < 0
                or not np.isfinite(weight).all()):
            raise ValueError("Invalid recovery hits")
    q, t, s = (np.concatenate(parts) for parts in zip(*batches))
    use = (q != t) & (s > 0)
    target = t[use].astype(np.int32, copy=False)
    score = s[use].astype(np.float64, copy=False)
    query = q[use].astype(np.int32, copy=False)
    _check_scores(len(sp), query, target, score)
    key = query * width + sp[target]
    best = np.zeros(len(sp) * width)
    np.maximum.at(best, key, score)

    # First occurrence resolves ties. A repeated hit from a second search
    # is not a distinct competitor, even if it has the top score.
    win = score == best[key]
    first = np.full(len(best), len(key), np.int32)
    np.minimum.at(first, key[win], np.flatnonzero(win).astype(np.int32))
    runner = np.zeros_like(best)
    distinct = target != target[first[key]]
    np.maximum.at(runner, key[distinct], score[distinct])
    used = best > 0
    counts = used.reshape(len(sp), width).sum(axis=1)
    offsets = np.r_[np.int64(0), np.cumsum(counts, dtype=np.int64)]
    return Leaders(offsets, target[first[used]], best[used], runner[used])


def collect(sp, h, groups, previous, split, masks):
    width = int(sp.max()) + 1
    q = np.repeat(np.arange(len(sp), dtype=np.int32), np.diff(h.offsets))
    t = h.target
    index = np.full((len(sp), width), -1, np.int32)
    index[q, sp[t]] = np.arange(len(t), dtype=np.int32)

    i = np.flatnonzero((groups[q] != groups[t]) & (sp[q] != sp[t]))
    a, b = q[i], t[i]
    j = index[b, sp[a]]
    island = split[a] | split[b]
    allowed = np.where(
        island,
        split[a] & split[b] & (previous[a] == previous[b]) & (j >= 0),
        ~np.any(masks[groups[a]] & masks[groups[b]], axis=1),
    )
    # An absent reverse hit is different from a conflicting reverse hit.
    allowed &= (j < 0) | ((a < b) & (t[j] == a))
    i, j, a, b, island = (v[allowed] for v in (i, j, a, b, island))
    best = h.score[i]
    other = np.where(j < 0, best, h.score[j])
    gap = 1. - np.maximum(h.runner_up[i] / best, np.where(j < 0, 0., h.runner_up[j] / other))
    own_a, own_b = index[a, sp[a]], index[b, sp[b]]
    margin = 1. - np.maximum(
        np.where(own_a < 0, 0., h.score[own_a] / best),
        np.where(own_b < 0, 0., h.score[own_b] / other),
    )
    level = np.minimum(best, other)
    active = ~island
    links = Links(a[active], b[active], level[active], gap[active], margin[active], j[active] >= 0)

    # Limit the number of island edges compared across third taxa at once.
    a, b = a[island], b[island]
    result = np.zeros((len(a), 5))
    result[:, 0], result[:, 1], result[:, 2] = level[island], gap[island], margin[island]
    taxon = np.arange(width)
    for start in range(0, len(a), 1024):
        block = slice(start, start + 1024)
        x, y = a[block], b[block]
        i, j = index[x], index[y]
        shared = (i >= 0) & (j >= 0) & (taxon != sp[x, None]) & (taxon != sp[y, None])
        agree = h.target[i] == h.target[j]
        conflict = (~agree & (h.score[i] > 1.05 * h.runner_up[i])
                    & (h.score[j] > 1.05 * h.runner_up[j]))
        result[block, 3] = (shared & agree).sum(axis=1)
        result[block, 4] = (shared & conflict).sum(axis=1)
    return links, (a, b, result)
