import itertools

import numpy as np
import pytest
from signed_copies import agreement, contrast, fill, position, prepare, Leaders


def make(m=6,copies=2):
    n = m*copies
    g = np.zeros(n,np.int32)
    sp = np.tile(np.arange(m),copies).astype(np.int32)
    e = np.empty(0,np.int32)
    h = Leaders(np.zeros(n+1,np.int64),e,e.astype(float),e.astype(float))
    x,y = np.array([(a+i*m,b+i*m) for a,b in itertools.combinations(range(m),2)
                     for i in range(copies)],dtype=np.int32).reshape(-1,2).T
    return g,sp,h,x,y,np.full(len(x),.3)


def test_two_parallel_lineages():
    args = make()
    moves,records,summary = prepare(*args)
    assert moves.tolist()==[1]*6+[-1]*6
    r, = records
    assert (r["joint"],r["broad"],r["shared"],r["genes"],r["fixed"])==(15,15,6,12,12)
    assert r["held"]==1 and r["lost"]==0 and r["unknown"]==0
    assert summary["with_contrast"]==1
    assert np.array_equal(prepare(*args[:3],*(a[::-1] for a in args[3:]))[0],moves)


def test_abstention():
    for args in [make(0),make(1,1),make(2,2),make(4,3),make(6,1),make(151)]:
        assert prepare(*args)[1]==[]
    g,sp,h,x,y,gap = make()
    assert not prepare(g,sp,h,x,y,gap*.1)[1]
    with pytest.raises(ValueError):
        prepare(g,sp,h,y,x,gap)


def test_identifiability_and_overlap():
    ident = np.eye(5)
    assert not position(ident)[0].any()
    ref = np.array([1,-1,1,-1,0])
    assert agreement(ref,-ref)==1 and agreement(ref,ref*0)==0
    assert agreement(ref,np.array([1,-1,0,-1,-1]))==.75
    s = contrast(4,np.array([0,1]),np.array([2,3]),np.array([0,2]),np.ones(2))
    assert np.array_equal(s[0],s[0].T)
    assert np.allclose(s[0].sum(axis=0),0) and not s[1:].any()


def test_fill_from_anchor_not_imputed():
    sp = np.arange(5,dtype=np.int32)
    h = Leaders(np.array([0,0,1,2,2,2]),np.array([2,3]),np.ones(2),np.zeros(2))
    signs,n = fill(np.arange(5),sp,h,np.array([1,-1,0,0,0],np.int8))
    assert n==2 and signs.tolist()==[1,-1,-1,1,1]
