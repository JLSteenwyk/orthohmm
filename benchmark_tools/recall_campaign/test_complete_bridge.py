import numpy as np
import pytest

from complete_bridge import integrate


def test_bridges_protect_entire_sources():
    g = np.array([0,0,1,2,2])
    split = np.array([5,6,1,7,8])
    joined = np.array([0,0,0,2,2])
    touched = np.array([True,True,True,False,False])
    new,stats = integrate(g,split,joined,touched)
    assert new.tolist()==[0,0,0,7,8]
    assert stats==dict(splits=1,blocked=1,moved=2)
    split[-1] = 2
    with pytest.raises(ValueError):
        integrate(g,split,joined,touched)
