import numpy as np
import pytest
from limit_check import accessible,scores


def test_alternating_and_collision():
    parent = np.array([0,0,1,4,3,3])
    group = np.array([1,2,2,3,0,1])
    x = accessible(parent,group)
    assert len(set(x[[0,1,2,4,5]]))==1 and x[3]!=x[0]
    with pytest.raises(ValueError):
        accessible(parent[:-1],group)


def test_independent_weights_and_smoothing():
    counts = [(5,1,4,3),(1,3,0,1)]
    p,r,f = scores("OrthoBench",counts)
    assert p==pytest.approx(8/18) and r==pytest.approx(8/12)
    assert scores("SwissTrees",counts)[0]==round((7/10+3/8)/2,8)
    p2,r2,f2 = scores("SwissTrees",counts,True)
    assert p2==round((7/9+3/5)/2,8) and p2<1
    with pytest.raises(ValueError):
        scores("OrthoBench",[(1,0,-1,1)])
