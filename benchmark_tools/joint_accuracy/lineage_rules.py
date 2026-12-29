"""J051. Observed lineage evidence for a whole change, without reference labels."""
from itertools import combinations, product

import numpy as np

import structural_stability as stability
from scope_gate import assignment, evidence

JOIN = ("", "C", "P", "S")
SPLIT = ("", "R", "H", "W", "Q")


def policies(mode):
    if mode not in ("seq", "phy"):
        raise ValueError("Invalid mode")
    joins = [x for x in JOIN if mode == "phy" or x != "C"]
    results = {}
    for add, drop, agree_add, agree_drop in product(joins, SPLIT, (False, True), (False, True)):
        if (not add and not drop) or (not add and agree_add) or (not drop and agree_drop):
            continue
        name = (add or "none") + "A" * agree_add + "_" + (drop or "none") + "A" * agree_drop
        results[name] = dict(mode=mode, policy=name, add=add, drop=drop,
                             agree_add=agree_add, agree_drop=agree_drop)
    return results


def distance_cutoffs(sp, background):
    """One vote per distinct taxon pair, not per available copy."""
    taxa, first, bins = np.unique(sp, return_index=True, return_inverse=True)
    raw = background[np.ix_(first, first)]
    if not np.array_equal(raw[np.ix_(bins, bins)], background):
        raise ValueError("Background depends on copy within one parent")
    values = raw[np.triu_indices(len(taxa), 1)]
    observed = values[values >= 0]
    if len(observed) < 3:
        return np.inf, np.inf
    return np.quantile(observed.astype(float), (.5, .75))


def parent_support(sp, daughter, similarity, background):
    """The weakest sibling comparison sets the support level for the entire root."""
    mid, upper = distance_cutoffs(sp, background)
    parents, copies = np.unique(daughter, return_inverse=True)
    taxa, first, species = np.unique(sp, return_index=True, return_inverse=True)
    separation = background[np.ix_(first, first)]
    if len(parents) < 2:
        raise ValueError("Not a split")
    active = np.zeros((len(parents), len(taxa)), bool)
    active[copies, species] = True
    if np.min(active.sum(1)) < 2:
        return 0
    # Max over all possible copies in this daughter/taxon combination.
    bins = np.cumsum(active).reshape(active.shape) - 1
    indices = bins[copies, species]
    best = np.zeros((active.sum(), active.sum()), similarity.dtype)
    np.maximum.at(best, np.ix_(indices, indices), similarity)
    weakest = 4
    for a, b in combinations(range(len(parents)), 2):
        common = np.flatnonzero(active[a] & active[b])
        if len(common) < 2:
            return 0
        i, j = np.triu_indices(len(common), 1)
        x, y = common[i], common[j]
        ax, ay, bx, by = bins[a, x], bins[a, y], bins[b, x], bins[b, y]
        inside = np.minimum(best[ax, ay], best[bx, by])
        crossed = np.maximum(best[ax, by], best[bx, ay])
        winners = inside > crossed
        if not winners.any():
            weakest = 1
            continue
        distance = separation[x[winners], y[winners]].max()
        level = 4 if distance >= upper else 3 if distance >= mid else 2
        weakest = min(weakest, level)
    return weakest


def classify(sp, before, after, original, calls, similarity, background):
    """Return nested support indices in JOIN, SPLIT. Zero means abstain."""
    n = len(sp)
    for values in (original, calls, similarity, background):
        if (values.shape != (n, n) or not np.array_equal(values, values.T)
                or not np.isfinite(values).all() or values[stability.together(sp)].any()):
            raise ValueError("Invalid evidence matrix")
    if before.shape != sp.shape or after.shape != sp.shape or original.dtype != bool or calls.dtype != bool:
        raise ValueError("Invalid lineage assignment")
    old, new = stability.together(before), stability.together(after)
    separate, combine = old & ~new, new & ~old
    add, drop = calls & ~original, original & ~calls
    if (original & ~old).any() or (calls & ~new).any() or not (add.any() or drop.any()):
        raise ValueError("Expected a legal revision")
    if add.any() and not drop.any() and combine.any() and not separate.any():
        same_species = stability.together(sp)
        if (combine & same_species).any():
            return 0, 0
        if not np.array_equal(add, combine):
            return 1, 0
        multiple = (same_species & new & ~np.eye(n, dtype=bool)).any(1)
        return (2 if multiple[combine.any(1)].any() else 3), 0
    if (drop.any() and not add.any() and separate.any() and not combine.any()
            and not (drop & ~separate).any()):
        weakest = 4
        for parent in np.unique(before[separate.any(1)]):
            pick = before == parent
            sub = np.ix_(pick, pick)
            level = parent_support(sp[pick], after[pick], similarity[sub], background[sub])
            weakest = min(weakest, level)
        return 0, weakest
    return 0, 0


def collect(d, blocks, proposal, ev, plan, p, q, z):
    fields = evidence.dense.FIELDS[d.mode]
    signals = [z[:, fields.index(k)] for k in ("self_relative", "filled_background")]
    weights = [assignment.opt.affinity(a, d.called, plan["t"], plan["b"]) for a in (p, q)]
    levels = np.zeros((len(ev.blocks), 3), np.int8)
    for i, j in enumerate(ev.blocks):
        b = blocks[j]
        m = b.members
        sp = d.sp[m]
        before, after = d.group[m], proposal.group[m]
        if np.any(proposal.events[b.index] == -2):
            raise ValueError("Partial proposal")

        def matrix(v):
            result = np.zeros((len(m), len(m)), dtype=v.dtype)
            result[b.x, b.y] = result[b.y, b.x] = v[b.index]
            return result

        base, revised = matrix(d.called), matrix(proposal.events >= 0)
        up, down = classify(sp, before, after, base, revised, *map(matrix, signals))
        agree = True
        for w in weights:
            group, calls, gain = stability.solve(d.mode, d.guide, sp, matrix(w), before, base)
            agree &= (gain and np.array_equal(calls, revised)
                      and np.array_equal(stability.together(group), stability.together(after)))
        if d.mode == "seq" and up == 1:
            raise ValueError("Sequence merge without a full product")
        levels[i] = up, down, int(agree)
    return levels


def select(levels, rule):
    if rule != policies(rule["mode"]).get(rule["policy"]):
        raise ValueError("Unknown decision")
    if (levels.ndim != 2 or levels.shape[1] != 3 or levels.dtype != np.int8 or np.any(levels < 0)
            or np.any(levels >= [len(JOIN), len(SPLIT), 2]) or np.any(levels[:, 0] * levels[:, 1])):
        raise ValueError("Invalid support levels")
    up, down, concur = levels.T
    take_join = (up >= JOIN.index(rule["add"])) if rule["add"] else np.zeros(len(up), bool)
    take_split = (down >= SPLIT.index(rule["drop"])) if rule["drop"] else np.zeros(len(up), bool)
    if rule["agree_add"]:
        take_join &= concur == 1
    if rule["agree_drop"]:
        take_split &= concur == 1
    return take_join | take_split
