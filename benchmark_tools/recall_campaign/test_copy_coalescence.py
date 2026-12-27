import numpy as np
import pytest
from scipy.sparse.csgraph import connected_components

import copy_coalescence as cc


def reference(g, sp, m):
    single = len(np.unique(sp))==len(sp)
    xy = np.maximum(m,m.T)
    peak = (xy*(g[:,None]!=g[None,:])).max(axis=1)
    high = np.array([peak[g==a].max() for a in g])
    blocks = [sp==s for s in np.unique(sp) if (sp==s).sum()>1]
    confirmed = all(peak[k].max()>0 for k in blocks)
    answer = [True,single]
    for code in cc.STYLES[2:]:
        limit,reach,method,witness = code.split(".")
        scores = xy if method=="either" else np.minimum(m,m.T)
        cutoff = high if limit=="source" else peak
        graph = (scores>0)&(scores>=np.maximum.outer(cutoff,cutoff))&(g[:,None]==g[None,:])
        if reach=="taxon":
            graph &= sp[:,None]==sp[None,:]
        _,part = connected_components(graph,directed=False)
        ok = all(len(set(part[k]))==1 for k in blocks)
        answer.append(high.min()>0 and ok and (confirmed or witness=="any"))
    return answer


@pytest.mark.parametrize("n",[3,6,16,40])
def test_graphs(n):
    rng = np.random.default_rng(123)
    for i in range(36):
        sp = rng.integers(0,n//2+1,n,dtype=np.int32)
        g = sp//max(1,n//5)
        if g.max()==g.min():
            continue
        m = rng.integers(0,5,(n,n)).astype(float)
        m[rng.random((n,n))<.7] = 0
        expected = reference(g,sp,m)
        assert np.array_equal(cc._check(g,sp,m),expected)
        assert np.array_equal(cc._check(g,sp,m.T),expected)
        assert np.array_equal(cc._check.py_func(g,sp,m),expected)


def test_tie_and_intermediate():
    a,b = np.array([0,0,0,1]),np.array([0,0,1,2])
    m = np.array([[0,0,6,6],[0,0,5,0],[0,0,0,0],[2,0,0,0]],float)
    flags = dict(zip(cc.STYLES,cc._check(a,b,m)))
    assert not flags["single"]
    assert flags["local.path.either.covered"]
    assert not flags["local.taxon.either.covered"]
    assert not flags["source.path.either.covered"]
    assert not flags["local.path.mutual.covered"]
    assert not any(cc._check(a,b,0*m)[2:])
    with pytest.raises(ValueError):
        cc._check(a,b*0,m)


def test_partition_integrity():
    g = np.array([0,0,1,2,3,3],np.int32)
    sp = np.array([0,0,1,2,0,3],np.int32)
    hops = np.array([0,0,0,1,2,5])
    target = np.array([2,1,1,0,3,5])
    score = np.array([4.,2.,5.,4.,2.,14.])
    owners = {"full":np.array([0,0,0,3]),"drop":np.array([0,0,2,3])}
    group = list(cc.decisions(g,sp,owners,[(hops,target,score)]))
    for name,owner,root,ok in group:
        assert list(root)==[0]
        assert np.array_equal(cc.apply(owner,root,ok,"all"),owner)
        assert np.array_equal(cc.apply(owner,root,ok,"single"),np.arange(4))
        assert np.array_equal(cc.apply(owner,root,ok,"local.taxon.mutual.covered"),owner)
    with pytest.raises(ValueError):
        list(cc.decisions(g,sp,dict(reversed(owners.items())),[]))
    with pytest.raises(ValueError):
        cc.adjacent(g,owners["full"],[(hops,target,score*np.nan)])
    with pytest.raises(ValueError):
        cc.adjacent(g,owners["full"],[(hops,target+len(g),score)])


def test_noninterference():
    g = np.array([0,1,2],np.int32)
    sp = g.copy()
    owner = np.array([0,0,0],np.int32)
    r,v = cc.checks(g,sp,owner,cc.adjacent(g,owner,[]))
    assert list(r)==[0] and list(v[0,:2])==[True,True] and not v[0,2:].any()
    assert not list(cc.decisions(g,sp,{},[]))
    r,v = cc.checks(g,sp,g,cc.adjacent(g,g,[]))
    assert len(r)==0 and v.shape==(0,18)
