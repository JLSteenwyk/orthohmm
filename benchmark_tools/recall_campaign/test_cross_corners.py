import itertools

import numpy as np
import pytest

from cross_corners import binary_cuts,paths,propose,pack


def tree(n):
    indices = np.arange(2*n+3)
    lca = np.full((len(indices),)*2,2*n+2)
    for i in range(2):
        sub = np.r_[indices[n*i:n*(i+1)],2*n+i]
        lca[np.ix_(sub,sub)] = 2*n+i
    np.fill_diagonal(lca,indices)
    return lca


def test_corner_density_and_seed_backtrack():
    sp = np.arange(4)
    lca = tree(2)
    assert binary_cuts(lca,4)[-1].tolist()==[-1,-1,1,1]
    native = np.array([2,3,6])
    empty = np.empty(0,np.int64)
    for seed in (empty,np.array([7])):
        result,counts = propose(sp,lca,native,seed)
        row, = result
        assert counts["corners"]==1 and row["key"]==7 and row["paths"]==row["clean_paths"]==1
        assert not row["separate"] and row["seed"]==bool(len(seed)) and row["density"]==1
    data,n = propose(sp,lca,native,empty,3)
    assert not len(data) and n["over_cap"]==1 and n["skipped"]==1
    with pytest.raises(ValueError):
        propose(sp,lca,native,native[:1])
    result,_ = propose(sp,lca,empty,np.array([7]))
    assert not result[0]["paths"] and result[0]["possible"]==0


def test_distinct_taxa_and_unresolved():
    sp = np.arange(6)
    keys = np.array([x*6+y for x in range(3) for y in range(3,6) if (x,y)!=(0,3)])
    f,_ = propose(sp,tree(3),keys,keys[:0])
    row, = f
    assert row["key"]==3 and row["separate"] and row["clean_paths"]==4
    sp[2] = 1
    f,_ = propose(sp,tree(3),keys,keys[:0])
    assert not f[0]["separate"]
    star = np.full((7,7),6)
    np.fill_diagonal(star,np.arange(7))
    f,counts = propose(sp,star,keys,keys[:0])
    assert len(f)==0 and counts["unresolved"]==8


def test_walks_vs_direct_enumeration():
    rng = np.random.default_rng(752)
    for n,m in ((2,3),(6,5),(9,7)):
        present = rng.random((n,m))<.7
        old = present & (rng.random((n,m))<.8)
        total,clean,possible = paths(present,old)
        for a,b in itertools.product(range(n),range(m)):
            def brute(mat):
                return sum(int(mat[a,j] and mat[i,j] and mat[i,b])
                    for i,j in itertools.product(range(n),range(m)) if i!=a and j!=b)
            assert total[a,b]==brute(present)
            assert clean[a,b]==(brute(old) if not old[a,b] else 0)
    assert pack(np.array([60000],np.int32),np.array([80000],np.int32),90000)[0]==5400080000
