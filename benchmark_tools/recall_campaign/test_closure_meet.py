from itertools import combinations
import numpy as np
import pytest

import closure_meet as m
from test_closure_verify import balanced


def compare(sp,g,edge_lists):
    n = len(sp)
    guide = balanced()
    ix = m.c.indexing(sp,guide)
    tables,sets = {},[]
    for j,edges in enumerate(edge_lists):
        tables[j],_ = m.c.represent(ix,sp,guide,edges)
        terms = m.c.f.cl.complete(sp,guide,edges,n*n)[0]
        sets.append(set(terms))
    ids = list(tables)
    fused = m.grouped(ix,tables,ids)
    assert np.array_equal(fused,m.grouped(ix,tables,ids[::-1]))
    true = set.intersection(*sets)
    values = np.array(sorted(true),np.int64)
    x,y = np.nonzero(np.triu(sp[:,None]!=sp,1))
    assert np.array_equal((x*n+y)[m.c.available(ix,fused,sp,guide,x,y)],values)
    exact = m.c.f.cl.complete(sp,guide,values,n*n)[0]
    assert np.array_equal(values,exact)
    block,counts = m.products(ix,fused,g)
    assert counts.sum()==len(true)
    # Independent naive propagation from each reached edge.
    old = g.copy()
    for k in values:
        i,j = divmod(k,n)
        old[old==old[i]] = old[j]
    assert np.array_equal(old[:,None]==old,block[:,None]==block)
    return true


@pytest.mark.parametrize("seed",range(6))
def test_three_input_conjunction(seed):
    rng = np.random.default_rng(seed)
    n = 18
    sp = rng.permutation(np.arange(n,dtype=np.int32)%4)
    g = rng.integers(0,n,size=n,dtype=np.int32)
    possible = np.array([x*n+y for x,y in combinations(range(n),2) if sp[x]!=sp[y]])
    for prob in (.03,.15,.28):
        compare(sp,g,[possible[rng.random(len(possible))<prob] for i in range(3)])


def test_same_signature_without_opposite_child():
    # Both 0,1 meet 2 or 3 at the root, but neither opposing leaf
    # is common. Intersecting just the labels at root over-merges.
    sp = np.arange(4,dtype=np.int32)
    assert not compare(sp,sp,[np.array([2,6]),np.array([3,7])])
    assert compare(sp,sp,[np.array([2,6]),np.array([1,6])])=={2,6}


def test_roster():
    assert len(m.ROSTER)==len(set(m.ROSTER))==39
