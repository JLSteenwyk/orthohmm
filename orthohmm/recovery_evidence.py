"""Sparse per-species evidence for the recovery of fragmented gene families."""

from typing import NamedTuple

import numpy as np
from numba import njit


def _compact(sp):
    width = int(sp.max(initial=0)) + 1
    return 0 < len(sp) and width <= 128 and width * len(sp) <= 2**21


class Leaders(NamedTuple):
    # Each query row has exactly one entry per observed species, in species order.
    offsets: np.ndarray
    target: np.ndarray
    score: np.ndarray
    runner_up: np.ndarray


class Links(NamedTuple):
    left: np.ndarray
    right: np.ndarray
    score: np.ndarray
    gap: np.ndarray
    copy_margin: np.ndarray
    reciprocal: np.ndarray


@njit(cache=True)
def _query_index(n, queries, targets, scores, order):
    offsets = np.zeros(n + 1, np.int64)
    for i, q in enumerate(queries):
        t = targets[i]
        if q < 0 or q >= n or t < 0 or t >= n:
            raise ValueError("Hit index outside the gene table")
        if not np.isfinite(scores[i]):
            raise ValueError("Non-finite HMM hit score")
        offsets[q + 1] += 1
    for i in range(n):
        offsets[i + 1] += offsets[i]
    # Scatter backwards so ties retain their original search order.
    for i in range(len(queries) - 1, -1, -1):
        q = queries[i]
        offsets[q + 1] -= 1
        order[offsets[q + 1]] = i
    offsets[:-1] = offsets[1:].copy()
    offsets[-1] = len(queries)
    return offsets


def _index(n, hits, index_dtype):
    q, t, score = (np.asarray(x) for x in hits)
    if (q.ndim != 1 or t.shape != q.shape or score.shape != q.shape or
            (len(q) and (q.dtype.kind not in "iu" or t.dtype.kind not in "iu"))):
        raise ValueError("Expected parallel arrays of HMM hits")
    order = np.empty(len(q), index_dtype)
    if q.dtype.kind != "i":
        q = q.astype(np.int64)
    if t.dtype.kind != "i":
        t = t.astype(np.int64)
    offsets = _query_index(n, q, t, score, order)
    # Homogeneous, read-only views allow Numba to visit disk-backed and new
    # batches together; do not change the caller's array flags.
    targets = np.ascontiguousarray(t, dtype=np.int32).view()
    values = np.ascontiguousarray(score, dtype=np.float64).view()
    targets.flags.writeable = values.flags.writeable = False
    return offsets, order, targets, values


@njit(cache=True)
def _counts(sp, tables):
    last = np.full(int(sp.max()) + 1, -1, np.int64)
    offsets = np.zeros(len(sp) + 1, np.int64)
    for q in range(len(sp)):
        count = 0
        for start, order, targets, scores in tables:
            for k in range(start[q], start[q + 1]):
                i = order[k]
                t = targets[i]
                if t != q and scores[i] > 0 and last[sp[t]] != q:
                    last[sp[t]] = q
                    count += 1
        offsets[q + 1] = offsets[q] + count
    return offsets


@njit(cache=True)
def _earlier_score(tables, q, position):
    # Recover the first observation only on a repeat. Positions count
    # every row in query order, including self hits and ignored scores.
    for start, order, targets, scores in tables:
        rows = start[q + 1] - start[q]
        if position < rows:
            return scores[order[start[q] + position]]
        position -= rows
    raise ValueError("Missing earlier HMM hit")


@njit(cache=True)
def _leaders(sp, tables):
    offsets = _counts(sp, tables)
    target = np.empty(offsets[-1], np.int32)
    score = np.empty(offsets[-1], np.float64)
    second = np.empty_like(score)
    width = int(sp.max()) + 1
    winner = np.full(width, -1, np.int32)
    top = np.zeros(width)
    runner = np.zeros(width)
    seen = np.empty(width, np.int32)
    # A position before the current query cannot be a repeated hit.
    last = np.full(len(sp), -1, tables[0][1].dtype)
    next_row = 0
    for q in range(len(sp)):
        used = 0
        first_row = next_row
        for start, order, targets, scores in tables:
            shift = next_row - start[q]
            next_row += start[q + 1] - start[q]
            for k in range(start[q], start[q + 1]):
                i = order[k]
                t, value = targets[i], scores[i]
                if q == t or value <= 0:
                    continue
                previous = last[t]
                if previous >= first_row:
                    if value != _earlier_score(tables, q, previous - first_row):
                        raise ValueError("Inconsistent score for repeated HMM hit")
                    continue
                last[t] = shift + k
                taxon = sp[t]
                if winner[taxon] == -1:
                    seen[used] = taxon
                    used += 1
                if value > top[taxon]:
                    runner[taxon] = top[taxon]
                    winner[taxon] = t
                    top[taxon] = value
                elif value > runner[taxon]:
                    runner[taxon] = value
        if used > 1:
            seen[:used].sort()
        for j in range(used):
            taxon = seen[j]
            pos = offsets[q] + j
            target[pos] = winner[taxon]
            score[pos] = top[taxon]
            second[pos] = runner[taxon]
            winner[taxon] = -1
            top[taxon] = runner[taxon] = 0.
    return Leaders(offsets, target, score, second)


def leaders(species, hits, supplement=None):
    """Keep the best hit and strongest distinct competitor, excluding self hits."""
    sp = np.asarray(species)
    if (sp.ndim != 1 or sp.size > np.iinfo(np.int32).max or
            (sp.size and (sp.dtype.kind not in "iu" or sp.min() < 0 or sp.max() >= len(sp)))):
        raise ValueError("Expected dense species IDs")
    sp = np.ascontiguousarray(sp, dtype=np.int32)
    batches = (hits,) if supplement is None else (hits, supplement)
    if _compact(sp) and sum(len(batch[0]) for batch in batches) <= 2**23:
        from .compact_recovery import ranked
        return ranked(sp, [tuple(np.asarray(a) for a in batch) for batch in batches])
    total = sum(len(batch[0]) for batch in batches)
    dtype = np.int32 if total <= np.iinfo(np.int32).max else np.int64
    tables = tuple(_index(len(sp), batch, dtype) for batch in batches)
    if not len(sp):
        return Leaders(np.zeros(1, np.int64), np.empty(0, np.int32), np.empty(0), np.empty(0))
    return _leaders(sp, tables)


@njit(cache=True)
def _find(sp, leaders, q, taxon):
    low, stop = leaders.offsets[q], leaders.offsets[q + 1]
    high = stop
    while low < high:
        mid = (low + high) // 2
        if sp[leaders.target[mid]] < taxon:
            low = mid + 1
        else:
            high = mid
    if low < stop and sp[leaders.target[low]] == taxon:
        return low
    return -1


@njit(cache=True)
def _agreement(sp, h, a, b):
    """Compare ranked matches only where both genes have evidence in a third taxon."""
    i, j = h.offsets[a], h.offsets[b]
    same = different = 0
    while i < h.offsets[a + 1] and j < h.offsets[b + 1]:
        u, v = h.target[i], h.target[j]
        if sp[u] == sp[v] and sp[u] != sp[a] and sp[u] != sp[b]:
            if u == v:
                same += 1
            elif h.score[i] > 1.05 * h.runner_up[i] and h.score[j] > 1.05 * h.runner_up[j]:
                different += 1
        if sp[u] <= sp[v]:
            i += 1
        if sp[v] <= sp[u]:
            j += 1
    return same, different


@njit(cache=True)
def _extract(sp, h, groups, split, previous, masks):
    links = []
    copies = []
    for a in range(len(sp)):
        u = groups[a]
        self_a = _find(sp, h, a, sp[a])
        for i in range(h.offsets[a], h.offsets[a + 1]):
            b = h.target[i]
            v = groups[b]
            if u == v or sp[a] == sp[b]:
                continue
            island = split[a] or split[b]
            if island:
                if not (split[a] and split[b] and previous[a] == previous[b] and a < b):
                    continue
            else:
                overlap = False
                for k in range(masks.shape[1]):
                    if masks[u, k] & masks[v, k]:
                        overlap = True
                        break
                if overlap:
                    continue
            j = _find(sp, h, b, sp[a])
            if j >= 0 and (h.target[j] != a or b < a):
                continue
            if island and j < 0:
                continue
            self_b = _find(sp, h, b, sp[b])
            score = h.score[i]
            other = h.score[j] if j >= 0 else score
            gap = 1. - max(h.runner_up[i] / score, h.runner_up[j] / other if j >= 0 else 0.)
            copy_margin = 1. - max(h.score[self_a] / score if self_a >= 0 else 0.,
                                  h.score[self_b] / other if self_b >= 0 else 0.)
            level = min(score, other)
            if island:
                agree, conflict = _agreement(sp, h, a, b)
                copies.append((a, b, level, gap, copy_margin, agree, conflict))
            else:
                links.append((a, b, level, gap, copy_margin, j >= 0))
    x, y = np.empty(len(links), np.int32), np.empty(len(links), np.int32)
    levels, gaps, margins = np.empty(len(x)), np.empty(len(x)), np.empty(len(x))
    reciprocal = np.empty(len(x), np.bool_)
    for i in range(len(x)):
        x[i], y[i], levels[i], gaps[i], margins[i], reciprocal[i] = links[i]
    left, right = np.empty(len(copies), np.int32), np.empty(len(copies), np.int32)
    rows = np.empty((len(copies), 5))
    for i in range(len(copies)):
        left[i], right[i], rows[i, 0], rows[i, 1], rows[i, 2], rows[i, 3], rows[i, 4] = copies[i]
    return Links(x, y, levels, gaps, margins, reciprocal), (left, right, rows)


def collect(sp, h, groups, previous, sizes, masks):
    """Separate intact complementary families from copies isolated by refinement."""
    split = (sizes[groups] == 1) & (np.bincount(previous)[previous] > 1)
    if _compact(sp):
        from .compact_recovery import collect as compact_collect
        return compact_collect(sp, h, groups, previous, split, masks)
    return _extract(sp, h, groups, split, previous, masks)
