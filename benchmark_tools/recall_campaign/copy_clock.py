"""R177: estimate relative divergence in previously split large candidate families."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from relative_divergence import centers


def distance(identity):
    if not np.isfinite(identity).all() or np.any((identity < 0) | (identity > 1)):
        raise ValueError("Expected finite fractions")
    return np.log(-np.log(np.clip(identity.astype(float), .01, .99)))


def cells(sp, x, y):
    # Unordered taxon pairs.
    a, b = sp[x].astype(np.int64), sp[y].astype(np.int64)
    if np.any(a == b):
        raise ValueError("Intraspecies comparison")
    return np.minimum(a, b)*(int(sp.max())+1) + np.maximum(a, b)


def background(sp, group, keys, identity):
    # Equal weight to each source family per taxon pair. Separate family
    # rate from taxon pair effect without using any benchmark labels.
    length = (int(sp.max())+1)**2
    a, b = np.divmod(keys, len(sp))
    if np.any(group[a] != group[b]):
        raise ValueError("Not a trusted source family")
    codes, j = np.unique(group[a].astype(np.int64)*length + cells(sp, a, b), return_inverse=True)
    families, taxa = np.divmod(codes, length)
    estimates, _ = centers(j, distance(identity), len(codes))
    rates = np.zeros(int(group.max())+1)
    for _ in range(3):
        expected, n = centers(taxa, estimates-rates[families], length)
        rates, _ = centers(families, estimates-expected[taxa], len(rates))
    return expected, n


def leaf_rate(sp, x, y, raw, trusted):
    # Duplicated taxa get one vote per leaf: retain the least divergent
    # available neighbor in that taxon, then take a median across taxa.
    width = int(sp.max())+1
    index = np.flatnonzero(trusted)
    a, b = x[index], y[index]
    focal = np.r_[a,b]
    peer = np.r_[b,a]
    code = focal.astype(np.int64)*width + sp[peer]
    order = np.argsort(code)
    labels, first = np.unique(code[order], return_index=True)
    if not len(labels):
        return np.zeros(len(sp)), np.zeros(len(sp), np.int64)
    sample = np.minimum.reduceat(np.tile(raw[index], 2)[order], first)
    return centers(labels//width, sample, len(sp))


def intact(group, shadow):
    m = int(group.max())+1
    minimum = np.full(m, len(group), np.int64)
    maximum = np.full(m, -1, np.int64)
    np.minimum.at(minimum, group, shadow)
    np.maximum.at(maximum, group, shadow)
    return ((minimum >= 0) & (minimum == maximum))[group]


def describe(sp, groups, bg, support, alignment, shadow, mode, complete):
    a, b = np.divmod(support["keys"], len(sp))
    hit, margin, _, cross, direct, recent, _ = alignment.T
    chosen = support[mode]
    if np.any(shadow[a[chosen]] < 0) or np.any(shadow[a[chosen]] != shadow[b[chosen]]):
        raise ValueError("Candidate pair not in declared expanded root")
    if not np.array_equal(np.isfinite(alignment).all(axis=1), complete):
        raise ValueError("Unverified alignment status")
    # The single-copy bypass has a pair call but deliberately no alignment.
    chosen = chosen & complete
    ok = intact(groups, shadow)
    valid = chosen & ok[a] & ok[b] & (hit > 0)
    expected, n = bg
    pair = cells(sp, a, b)
    enough = n[pair] >= 10
    residue = distance(np.where(chosen, hit, .5)) - expected[pair]
    rates, degree = leaf_rate(sp, a, b, residue, chosen & (hit > 0) & enough)
    leaf = (rates[a] + rates[b]) * .5
    return dict(valid=valid, eligible=valid & (groups[a] != groups[b]), reliable=enough,
                degree=np.minimum(degree[a], degree[b]), excess=residue-leaf,
                slower=residue-np.minimum(rates[a], rates[b]), absolute=residue,
                clear=(cross <= 0.) & (margin > 0.), direct=(cross <= 0.) & (direct >= 0.),
                copy=(cross <= 0.) & ((margin > .025) | (recent > .025)))


def rules(f, m, support):
    for label, values in (("mafft", (m,)), ("famsa", (f,)), ("dual", (m, f))):
        both = lambda name: np.logical_and.reduce([r[name] for r in values])
        upper = lambda name: np.maximum.reduce([r[name] for r in values])
        eligible = both("eligible")
        yield label+"_tree", eligible
        voters = np.minimum.reduce([r["degree"] for r in values])
        eligible = eligible & (voters >= 3) & both("reliable")
        equal = upper("excess")
        slow = upper("slower")
        for cap in (1., 1.25, 1.5):
            at = eligible & (equal <= np.log(cap))
            reliable = eligible & (slow <= np.log(cap))
            for key, use in (
                    ("plain", at), ("both_sides", reliable), ("clear", at & both("clear")),
                    ("resolved", reliable & both("direct")), ("copy", at & both("copy")),
                    ("rbh", at & support["rbh"]), ("old", at & (upper("absolute") <= np.log(cap))),
                    ("repeated", reliable & (voters >= 8)),
                    ("tree_direct", at & both("direct") & (voters >= 5))):
                yield f"{label}_{cap}_{key}", use


def project(groups, keys):
    n = len(groups)
    a, b = np.divmod(keys, n)
    if np.any(groups[a] == groups[b]):
        raise ValueError("Only cross-root proposals")
    m = int(groups.max())+1
    edges = coo_matrix((np.ones(len(keys), bool), (groups[a], groups[b])), shape=(m,m))
    components, labels = connected_components(edges.tocsr(), directed=False)
    return labels[groups], int(m-components)
