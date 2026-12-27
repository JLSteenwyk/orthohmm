import itertools

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from second_slots import capacity,certify


def test_competition():
    # All three from taxon 1 would compete for the same taxon-0 query.
    q,t = np.array([0,0,0]),np.arange(1,4)
    sp = np.array([0,1,1,1])
    a = np.ones(3,bool)
    b = np.array([False,True,False])
    expect = dict(slots=2,two_way=1,one_slot=2,cover_pairs=1,cover_slots=1)
    assert capacity(q,t,sp,a,b)==capacity(t,q,sp,b,a)==expect
    assert capacity(q,t,np.arange(4),a,b)["one_slot"]==3
    assert capacity(q[:0],t[:0],sp,a[:0],b[:0])["one_slot"]==0
    with pytest.raises(ValueError):
        capacity(q,t,sp,b,b)
    with pytest.raises(ValueError):
        capacity(q,q,sp,a,b)


def test_all_direction_patterns():
    q,t = np.array(list(itertools.product(range(2),range(2,4)))).T
    sp = np.array([0,0,1,1])
    for mask in itertools.product((1,2,3),repeat=4):
        a,b = np.array(mask)!=2,np.array(mask)!=1
        options = [[None]+[j for j,ok in ((x,m),(y,n)) if ok]
                   for x,y,m,n in zip(q,t,a,b,strict=True)]
        optimum = max(len(set(z)-{None}) for z in itertools.product(*options))
        result = capacity(q,t,sp,a,b)
        assert result["one_slot"]==optimum==result["cover_pairs"]+result["cover_slots"]


@pytest.mark.parametrize("assignment",([0,0],[1,0],[2,1],[-1,1],[1,-1],[-1,-1],[0]))
def test_reject_invalid_or_suboptimal(assignment):
    # The fifth case requires an augmenting path of length three.
    with pytest.raises(ValueError):
        certify(csr_matrix([[1,1],[0,1]]),np.array(assignment))
