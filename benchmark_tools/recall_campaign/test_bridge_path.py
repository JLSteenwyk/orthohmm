from itertools import product
import numpy as np
import pytest
import bridge_path as path


def test_boolean_extensions_equal_explicit_paths():
    rng = np.random.default_rng(226)
    for m,n in ((1,1),(2,3),(5,8)):
        left,right,d = (rng.random(s)<.35 for s in ((m,m),(n,n),(m,n)))
        for h in (left,right):
            h |= h.T
            np.fill_diagonal(h,False)
        actual = path.extensions(left,right,d)
        for i,j in product(range(m),range(n)):
            a = any(left[i,u] and d[u,j] for u in range(m))
            b = any(right[v,j] and d[i,v] for v in range(n))
            c = any(left[i,u] and d[u,v] and right[v,j] for u,v in product(range(m),range(n)))
            x = d[i,j]
            assert actual[:,i,j].tolist()==[x,x or (a and b),x or a or b,x or a or b or c]


def test_access_mixed_copy_coverage_and_ambiguous_roles():
    sp = np.array([1,0,1,2,3])
    g = np.array([1,0,1,0,1])
    info = dict(a=np.array([0]),b=np.array([1]),n=np.array([6]))
    # gene 0 only has a direct hit to 1, gene 2 remains unsupported.
    keys = np.array([1,3,7,9,13,19])
    prior = np.array([4,8])
    anchor = np.zeros((2,6),bool)
    anchor[0,0] = True
    calls,allowed,_ = path.project(g,sp,prior,info,keys,anchor)
    assert calls[0,0].tolist()==[True,False,False,False,False,False]
    assert keys[calls[0,-1]].tolist()==[1,3,9,19]
    assert allowed[0,-1,:,0].tolist()==[True,True,False]
    assert not allowed[1].any()
    with pytest.raises(ValueError):
        path.project(g,sp,prior,info,keys[:-1],anchor[:,:-1])


def test_path_empty_and_tied_competitive_anchor():
    g = sp = np.arange(3)
    z = path.rec.Leaders(np.array([0,1,1,1]),np.array([1]),np.array([5.]),np.array([5.]))
    assert path.unbeaten(np.array([0,0,2]),np.array([1,1,0]),sp,z,np.array([4.9,5.,1.])).tolist()==[False,True,True]
    empty = np.array([],np.int64)
    info = dict.fromkeys(("a","b","n"),empty)
    scores = dict.fromkeys(("keys","evalue","score"),empty)
    choices = list(path.policies("none",g,sp,empty,z,info,empty,scores))
    assert len(choices)==25 and not any(len(keys) or len(active) for _,active,keys in choices)
