import numpy as np
import pytest
from screen_influence import variants


def test_entire_component_is_vetoed():
    g = np.arange(7)
    signals = dict(x=np.array([0,1,3,5]),y=np.array([1,2,4,6]),gap=np.array([.4,.1,.3,.8]),
                   reciprocal=np.array([1,1,1,0],bool))
    owner = np.array([0,0,0,3,3,5,5])
    actual = {guard:q for base,guard,q in variants(g,signals,dict(raw=owner))}
    np.testing.assert_array_equal(actual["all"],owner)
    np.testing.assert_array_equal(actual["reciprocal"],[0,0,0,3,3,5,6])
    np.testing.assert_array_equal(actual["margin"],[0,1,2,3,3,5,6])
    with pytest.raises(ValueError):
        list(variants(g,signals,dict(raw=owner[::-1])))
