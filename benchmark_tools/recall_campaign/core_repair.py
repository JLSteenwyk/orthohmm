"""R009 development: recover nonoverlapping single-copy islands in shattered clusters.

No references, gene names, species names or filenames are used to make decisions.
"""
from dataclasses import dataclass, asdict

import numpy as np
from numba import njit


@njit(cache=True)
def top_hits(queries, targets, scores, sp, local, focal, width):
    primary = np.zeros((len(focal), width), np.float64)
    second = np.zeros_like(primary)
    winner = np.full(primary.shape, -1, np.int32)
    for i in range(len(queries)):
        a = local[queries[i]]
        t = targets[i]
        if a == -1 or t == queries[i]:
            continue
        s = sp[t]
        w = scores[i]
        if w > primary[a, s]:
            second[a, s] = primary[a, s]
            winner[a, s] = t
            primary[a, s] = w
        elif t != winner[a, s] and w > second[a, s]:
            second[a, s] = w
    return primary, second, winner


@njit(cache=True)
def features(focal, local, sp, pre, primary, second, winner):
    size = len(focal) * winner.shape[1]
    x = np.empty(size, np.int32)
    y = np.empty(size, np.int32)
    data = np.empty((size, 6), np.float64)
    k = 0
    for i in range(len(focal)):
        a = focal[i]
        sa = sp[a]
        for sb in range(winner.shape[1]):
            b = winner[i, sb]
            if b <= a or sa == sb or pre[a] != pre[b]:
                continue
            j = local[b]
            if j < 0 or winner[j, sa] != a:
                continue
            sa_score, sb_score = primary[i, sb], primary[j, sa]
            gap = 1-max(second[i, sb]/sa_score, second[j, sa]/sb_score)
            copy = 1-max(primary[i, sa]/sa_score, primary[j, sb]/sb_score)
            agree, conflict = 0, 0
            for tax in range(winner.shape[1]):
                if tax == sa or tax == sb:
                    continue
                u, v = winner[i, tax], winner[j, tax]
                if u < 0 or v < 0:
                    continue
                if u == v:
                    agree += 1
                elif (primary[i, tax] > 1.05*second[i, tax] and
                      primary[j, tax] > 1.05*second[j, tax]):
                    conflict += 1
            x[k], y[k] = a, b
            data[k, 0], data[k, 1] = min(sa_score, sb_score), gap
            data[k, 2], data[k, 3] = copy, agree
            data[k, 4], data[k, 5] = conflict, max(sa_score, sb_score)
            k += 1
    return x[:k].copy(), y[:k].copy(), data[:k].copy()


def prepare(pre, baseline, sp, q, t, s):
    indices = np.flatnonzero((np.bincount(pre)[pre] > 1) & (np.bincount(baseline)[baseline] == 1))
    local = np.full(len(sp), -1, np.int32)
    local[indices] = np.arange(len(indices), dtype=np.int32)
    width = int(sp.max()) + 1
    primary, second, winner = top_hits(q, t, s, sp, local, indices, width)
    return features(indices, local, sp, pre, primary, second, winner)


@dataclass(frozen=True)
class Rule:
    name: str
    floor: float = 0.
    gap: float = 0.
    copy: float = -np.inf
    witnesses: int = 0
    conflicts: float = np.inf
    density: float = 0.
    strict: bool = False


def rules():
    yield Rule("mutual")
    yield Rule("clique", density=1.)
    yield Rule("witness", witnesses=1, conflicts=0)
    yield Rule("inparalog", copy=0., gap=.05)
    for g in (.05, .15, .3):
        for c in (False, True):
            ident = str(int(g*100)) + ("copy" if c else "gap")
            for w in (0, 2):
                for mode in ("dense", "clique"):
                    yield Rule(f"{ident}-{w}-{mode}", floor=1., gap=g, copy=0. if c else -np.inf,
                               witnesses=w, conflicts=0 if w else np.inf,
                               density=.5 if mode == "dense" else 1.)


def islands(sp, pre, baseline, x, y, data, rule):
    score, gap, copy, agreement, conflict, maximum = data.T
    free = np.bincount(baseline)[baseline] == 1
    mask = (free[x] & free[y] & (pre[x] == pre[y]) & (score >= rule.floor)
            & (gap >= rule.gap) & (copy >= rule.copy) & (agreement >= rule.witnesses)
            & (conflict <= rule.conflicts))
    a, b = x[mask], y[mask]
    priority = (score*(1+gap)*(1+np.log1p(agreement))/(1+conflict))[mask]
    order = np.lexsort((b, a, -priority))
    root, groups, species = {}, {}, {}
    adj = set()
    if rule.density:
        adj = set(zip(a.tolist(), b.tolist()))
    for u, v in zip(a[order].tolist(), b[order].tolist()):
        i, j = root.get(u, u), root.get(v, v)
        if i == j:
            continue
        lhs, rhs = groups.get(i, [i]), groups.get(j, [j])
        left, right = species.get(i, {sp[i]}), species.get(j, {sp[j]})
        if not left.isdisjoint(right):
            continue
        if rule.density:
            observed = sum((min(p, q), max(p, q)) in adj for p in lhs for q in rhs)
            if observed < rule.density * len(lhs)*len(rhs):
                continue
        if (len(lhs), -i) < (len(rhs), -j):
            i, j, lhs, rhs = j, i, rhs, lhs
        groups[i], species[i] = lhs + rhs, left | right
        for g in rhs:
            root[g] = i
        groups.pop(j, None)
        species.pop(j, None)
    return sorted(tuple(sorted(g)) for g in groups.values())
