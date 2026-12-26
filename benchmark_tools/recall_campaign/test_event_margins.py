"""Small reference sums explicitly enumerate histories under each possible root."""
from functools import lru_cache
from itertools import product
import math

import numpy as np
import pytest

import event_margins as m


GUIDE = [(-1, -1)]*4 + [(0,1), (2,3), (4,5)]


def caterpillar(n):
    if n == 2:
        return [(0,1)]
    return ([(0,n),(n-1,2*n-3)] + [(i,n+i-1) for i in range(1,n-1)]
            + [(i,i+1) for i in range(n,2*n-3)])


def brute(guide, species, edges, d, loss):
    n = len(species)
    clades = []
    for i, (a,b) in enumerate(guide):
        clades.append({i} if a < 0 else clades[a] | clades[b])
    first = next(i for i, taxa in enumerate(clades) if set(species) <= taxa)
    neighbors = [[] for _ in range(2*n-2)]
    for u,v in edges:
        neighbors[u].append(v)
        neighbors[v].append(u)

    def rooted(u, v):
        if u < n:
            return (u,)
        return tuple(rooted(e, u) for e in neighbors[u] if e != v)

    def leaves(t):
        if len(t) == 1:
            return list(t)
        return leaves(t[0])+leaves(t[1])

    @lru_cache(None)
    def paths(t, s):
        if not {species[i] for i in leaves(t)} <= clades[s]:
            return []
        x, y = guide[s]
        if x < 0 and len(t) == 1:
            return [(1.-d, ())]
        results = []
        if x >= 0:
            for child in (x,y):
                for p, found in paths(t, child):
                    results.append((p*(1.-d)*loss/(1.+loss), found))
        if len(t) == 2:
            a,b = t
            for left,right in ((a,b),(b,a)):
                for (p,f), (q,g) in product(paths(left,s),paths(right,s)):
                    results.append((d*p*q, f+g))
            if x >= 0:
                pairs = tuple(product(leaves(a),leaves(b)))
                for left,right in ((a,b),(b,a)):
                    for (p,f), (q,g) in product(paths(left,x),paths(right,y)):
                        results.append(((1.-d)*(1.-loss)/(1.+loss)*p*q, f+g+pairs))
        return results
    result = np.zeros((n,n))
    masses = []
    for u,v in edges:
        assignments = paths((rooted(u,v),rooted(v,u)), first)
        masses.append(math.fsum(p for p,_ in assignments))
        for p, observations in assignments:
            for a,b in observations:
                result[a,b] += p
                result[b,a] += p
    z = math.fsum(masses)
    return result/z, np.array(masses)/z, math.log(z)


@pytest.mark.parametrize("rates", m.TURNOVER)
@pytest.mark.parametrize("tips", [(0,0),(1,2),(0,0,1),(0,1,2,3),(0,2,1,3),
                                   (0,1,0,1),(0,1,2,3,2),(1,1,1,1),(1,1,3,0,2)])
def test_enumeration(tips,rates):
    edges = caterpillar(len(tips))
    expected = brute(GUIDE,tips,edges,*rates)
    actual = m.marginal(m.build(GUIDE,tips,edges),*rates)
    for x,y in zip(expected,actual,strict=True):
        np.testing.assert_allclose(x,y,rtol=1e-11,atol=1e-13)


def test_guide_sibling_order_and_tip_permutation():
    n = 31
    rng = np.random.default_rng(61125)
    tip = rng.integers(4,size=n)
    idx = np.arange(2*n-2)
    rng.shuffle(idx[:n])
    rng.shuffle(idx[n:])
    edges = np.array(caterpillar(n))
    new = np.empty_like(tip)
    new[idx[:n]] = tip
    guide = np.array(GUIDE)
    first, roots, z = m.marginal(m.build(guide,tip,edges),.1,.5)
    second, other, w = m.marginal(m.build(guide[:,::-1],new,idx[edges[::-1,::-1]]),.1,.5)
    np.testing.assert_allclose(first,second[idx[:n]][:,idx[:n]],atol=1e-12)
    np.testing.assert_allclose(roots,other[::-1],atol=1e-12)
    assert z == pytest.approx(w,abs=1e-12)


def test_deep_tree():
    n = 1000
    tip = np.arange(n)%4
    weight,roots,z = m.marginal(m.build(GUIDE,tip,caterpillar(n)),.02,.1)
    assert math.isfinite(z) and z < -1000
    assert np.isclose(roots.sum(), 1)
    assert np.any(weight>0)
    assert np.all(weight[::4,::4]==0)


@pytest.mark.parametrize("guide,tip,edges", [
    (GUIDE,[1,1,2],[(0,3),(1,3),(0,2)]),
    (GUIDE,[1,2,4],caterpillar(3)),
    (GUIDE,[0,1],[(0,2)]),
    (GUIDE,[0,1],[(0,0)]),
    (GUIDE,[0,1.5],[(0,1)]),
    (GUIDE[:-1],[1,1],[(0,1)]),
    (GUIDE[:-1]+[(3,5)],[1,1],[(0,1)])
])
def test_invalid(guide,tip,edges):
    with pytest.raises(ValueError):
        m.build(guide,tip,edges)


@pytest.mark.parametrize("rates", [(0, .3),(.5,.1),(.25,1),(.25,0)])
def test_invalid_parameters(rates):
    with pytest.raises(ValueError):
        m.marginal(m.build(GUIDE,[2,3],[(0,1)]),*rates)
