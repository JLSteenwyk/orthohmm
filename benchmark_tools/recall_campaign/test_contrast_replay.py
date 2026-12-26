import numpy as np
import pytest
from contrast_replay import one


def test_additions_after_capacity_are_supported():
    z = dict(keys=np.array([1,4,5]),site=np.array([[0,0,0,60,0,0],[1,1,60,60,-1,2],[1,1,60,60,-2,-2]]))
    select = np.ones(3,bool)
    reports = list(one("external",z,select,np.array([4])))
    assert reports[2]["pairs"]==2
    assert reports[3]["pairs"]==reports[3]["young_only"]==1
    with pytest.raises(ValueError):
        list(one("external",z,select,np.array([5])))
