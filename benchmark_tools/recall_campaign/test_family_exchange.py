"""Compare the R913 vectorized exchange to whole-set substitutions."""
from itertools import combinations

import numpy as np
import pytest

import family_exchange as ex


def independent(a, b, sp, grain, rule):
    n = len(sp)
    old, new = [set(divmod(int(k), n) for k in z.pairs) for z in (a, b)]

    def partners(pairs, target, other):
        return [v if u == target else u for u, v in pairs
                if target in (u, v) and sp[v if u == target else u] == sp[other]]

    labels = [a.groups, b.groups]
    if grain == "candidate":
        labels += [a.candidate, b.candidate]
    seen, chosen, output = set(), set(), set()
    for i in range(n):
        if i in seen:
            continue
        domain = {i}
        while True:
            extend = {v for u in domain for v in range(n)
                      if any(c[u] == c[v] for c in labels)}
            if extend == domain:
                break
            domain = extend
        seen.update(domain)
        x, y = ({(u, v) for u, v in p if u in domain} for p in (old, new))
        ok = x < y and all(a.groups[u] != a.groups[v] or b.groups[u] == b.groups[v]
                           for u, v in combinations(domain, 2))
        if rule != "all":
            for s, t in y - x:
                for u, v in ((s, t), (t, s)):
                    if partners(x, u, v) or (rule == "unique" and len(partners(y, u, v)) != 1):
                        ok = False
        output.update(y if ok else x)
        if ok:
            chosen.update(domain)
    groups = [{j for j in range(n) if p[i] == p[j]}
              for i in range(n) for p in [b.groups if i in chosen else a.groups]]
    return groups, sorted(i*n + j for i, j in output), sorted(chosen)


def compare(a, b, sp):
    results = list(ex.route(a, b, sp))
    assert len(results) == 6
    for grain, rule, g, k, stats in results:
        groups, calls, chosen = independent(a, b, sp, grain, rule)
        assert calls == list(k)
        assert stats["accepted_sha"] == ex.fingerprint(chosen)
        assert stats["members"] == len(chosen)
        assert groups == [set(np.flatnonzero(g == p)) for p in g]
        assert stats["added"] == len(k) - len(a.pairs)
    return [t[-1]["added"] for t in results]


def test_vacancies():
    # Three separate blocks: new one-to-one, new co-orthologs, occupied.
    sp = np.array([0, 1, 0, 1, 1, 0, 1, 1])
    membership = np.array([1, 1, 3, 3, 3, 6, 6, 6])
    a = ex.Product(membership, membership, np.array([46]))
    b = ex.Product(membership, membership, np.array([1, 19, 20, 46, 47]))
    assert compare(a, b, sp) == [4, 3, 1, 4, 3, 1]


def test_split_and_loss_can_veto_a_whole_tree():
    sp = np.arange(6)
    c = np.array([0, 0, 0, 0, 0, 0])
    a = ex.Product(c, np.array([0, 0, 2, 2, 4, 5]), np.array([1]))
    b = ex.Product(c, np.array([0, 0, 2, 3, 4, 4]), np.array([29]))
    assert compare(a, b, sp) == [0, 0, 0, 1, 1, 1]
    for p in (a, ex.Product(c, a.groups, np.array([], np.int64))):
        assert compare(p, p, sp) == [0]*6


def test_uneven_inputs():
    rng = np.random.default_rng(61913)
    for n in range(1, 21):
        sp = rng.integers(0, min(n, 5), size=n)

        def proposals():
            candidate, groups = [rng.integers(0, n, n) for _ in range(2)]
            keys = [i*n+j for i, j in combinations(range(n), 2)
                    if groups[i] == groups[j] and sp[i] != sp[j] and rng.random() < .6]
            return ex.Product(candidate, groups, np.array(keys, np.int64))

        for _ in range(4):
            compare(proposals(), proposals(), sp)


@pytest.mark.parametrize("invalid", ([1, 1], [-1], [0], [3], [4], [9], [6], [2]))
def test_invalid_pair(invalid):
    sp = np.array([0, 1, 0])
    x = ex.Product(sp, np.array([1, 1, 2]), np.array(invalid, np.int64))
    with pytest.raises(ValueError):
        list(ex.route(x, x, sp))
