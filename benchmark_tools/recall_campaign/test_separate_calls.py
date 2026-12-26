import numpy as np
import pytest
import separate_calls as s


def test_trees_are_not_replaced_by_profile_closure(monkeypatch):
    g = np.arange(8,dtype=np.int32)
    w = np.array([2,4],np.int64)
    wp = np.arange(1,8,dtype=np.int64)
    votes = np.zeros((5,9),np.int16)
    votes[:,0] = [0,1,2,2,2]
    votes[:,1] = [0,1,0,1,1]
    votes[:,3] = [0,1,0,1,1]
    votes[-1,6] = 1
    monkeypatch.setattr(s,"witnesses",lambda sp,g,h,p:votes)
    out = {k:v.tolist() for k,v in s.issue(g,g,None,w,wp)}
    assert out==dict(W0=[2,4],WR=[2,4,5,6,7],WT=[2,4,6],WH=[2,3,4,5,6,7],WP=wp.tolist())
    with pytest.raises(ValueError):
        list(s.issue(g,g,None,w,np.array([1,2])))
