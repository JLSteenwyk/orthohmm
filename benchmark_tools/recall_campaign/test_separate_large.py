import pytest
import numpy as np
import separate_large as m


def test_w_is_mandatory_and_only_triangles_pass(monkeypatch):
    g = np.arange(5)
    w = np.array([3])
    p = np.array([1,2,3,4])
    votes = np.zeros((3,9),np.int16)
    votes[:,0] = 2
    votes[0,3] = votes[2,3] = 1
    votes[2,6] = 1
    monkeypatch.setattr(m,"witnesses",lambda sp,g,h,p:votes)
    assert m.select(g,g,None,w,p).tolist()==[1,3]
    assert m.select(g,g,None,w,w).tolist()==[3]
    with pytest.raises(ValueError):
        m.select(g,g,None,w,p[:2])
