import numpy as np
import pytest

from lineage_sites import check


def test_identical_overlap():
    old = dict(keys=np.array([0,1,3,6]),values=np.array([5,7,3,-1]))
    keys = np.array([1,4,6])
    values = np.array([7,8,-1])
    prior = np.array([True,False,True])
    check(keys,values,prior,old)
    with pytest.raises(ValueError):
        check(keys,values,~prior,old)
    with pytest.raises(ValueError):
        check(keys,values+1,prior,old)
