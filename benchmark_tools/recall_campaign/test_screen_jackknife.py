import numpy as np
import pytest

from screen_jackknife import agreement


def test_jackknife_whole_support_needs_same_sites():
    # Different failures make each 3/4, but simultaneous support just 2/4.
    result = agreement(np.array([0,1,1,0,4]),np.array([1,13,19]),
              np.array([[0,1,1,1],[1,0,1,1],[1,0,0,1]],bool))
    assert result.tolist()==[[False,False,True,True],[False,False,True,True],[True,False,False,True]]
    with pytest.raises(ValueError):
        agreement(np.zeros(3,int),np.array([1]),np.zeros((1,4),bool))
