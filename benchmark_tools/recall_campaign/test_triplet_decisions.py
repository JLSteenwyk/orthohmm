from itertools import combinations

import numpy as np
import pytest

from triplet_decisions import candidates, matching, Verify


def test_join_and_directionality():
    # 0 and 4 are adjacent child modules. An isolated HMM witness
    # in the reverse order must bring the whole join, not a single edge.
    x = np.zeros((4,13),np.int64)
    x[:,0] = [1,3,9,11]
    x[:,1:3] = [[0,4],[4,0],[4,2],[5,6]]
    x[[0,1,2],3] = 1
    x[[2,3],4] = 1
    x[:,10] = [0,1,0,4]
    x[1,11] = 1
    data = {k:v.tolist() for k,v,_ in candidates(x,8,np.array([0,2,1,1]))}
    assert len(data)==36
    assert data["join.taxa0.hmm0.unique"] == []
    assert data["join.taxa0.hmm0.greedy"] == [1,3]
    assert data["join.taxa2.hmm2.unique"] == [1,3]
    assert data["one.taxa1.hmm1.unique"] == [11]
    assert data["one.taxa0.hmm2.unique"] == []


def test_no_shared_sibling():
    a,b = np.array(list(combinations(range(6),2))).T
    weights = np.arange(1,len(a)+1)
    ids = matching(a,b,weights,weights,np.arange(len(a)),6,True)
    assert len(set(np.r_[a[ids],b[ids]])) == 2*ids.sum() == 6
    assert not matching(a,b,weights,weights,np.arange(len(a)),6,False).any()


def test_check_composition():
    old = dict(groups=np.array([4,4,4,4,5]),keys=np.array([1,13]))
    v = Verify(old,np.arange(5))
    assert v.check(np.empty(0,np.int64)) == 0
    with pytest.raises(ValueError,match="P4"):
        v.check(np.array([7]))
    assert v.check(np.array([2,7])) == 1
    assert v.check(np.array([2,3,7,8])) == 1
    for bad in ([2,2],[1],[4],[5],[-4]):
        with pytest.raises(ValueError):
            v.check(np.array(bad))


def test_duplicate_gene_copies():
    v = Verify(dict(groups=np.zeros(4,int),keys=np.array([3,7])),np.array([1,1,2,3]))
    with pytest.raises(ValueError):
        v.check(np.array([1]))
    assert v.check(np.array([2,6])) == 1
