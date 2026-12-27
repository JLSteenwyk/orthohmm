import numpy as np
import pytest

import search_contrast as sc


def example():
    q = np.array([0,0,0,0,1],np.int32)
    t = np.array([1,2,3,4,4],np.int32)
    raw = np.array([10,10,4,13,20])
    length = np.array([4,5,2,3,2],np.int32)
    score = raw/np.sqrt(length[q]*length[t])
    sp = np.array([0,1,1,0,1],np.int32)
    x,y = np.array([0,0,0,1,2]),np.array([2,1,3,3,0])
    return x,y,q,t,score,sp,length


def test_lexical_tie():
    a = example()
    expected = [[3,2,1,0,0],[10,10,4,0,0],[1,1,0,0,0],[3,3,1,0,0]]
    assert np.array_equal(sc.probe_rank(*a),expected)
    assert np.array_equal(sc.probe_rank.py_func(*a),expected)
    assert np.array_equal(sc.counts(a[2],a[3],a[5],2)[:2],[[1,3],[0,1]])
    x,y,q,t,z,sp,l = a
    z[0]*=1.00001
    with pytest.raises(ValueError):
        sc.probe_rank(x,y,q,t,z,sp,l)
    with pytest.raises(ValueError):
        sc.monotone(q[::-1])


def test_top100():
    n = 109
    x = np.zeros(n,dtype=np.int32)
    y = np.arange(1,n+1,dtype=np.int32)
    sp = np.ones(n+1,dtype=np.int32)
    length = np.full(n+1,4,np.int32)
    score = np.ones(n)
    full = sc.probe_rank(x,y,x,y,score,sp,length)
    short = sc.probe_rank(x,y,x[:100],y[:100],score[:100],sp,length)
    sc.readback(full,short)
    short[0][5]=0
    with pytest.raises(ValueError):
        sc.readback(full,short)
    y[1]=y[0]
    with pytest.raises(ValueError):
        sc.probe_rank(x,y,x,y,score,sp,length)
