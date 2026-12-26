import numpy as np
import pytest

from large_corners import additions
from test_cross_corners import tree


def test_large_corners_two_witnesses_and_membership():
    g = np.zeros(6,np.int32)
    sp = np.arange(6)
    old = np.array([i*6+j for i in range(3) for j in range(3,6) if (i,j)!=(0,3)])
    mode,detail = additions(g,sp,old,np.empty(0,np.int64),tree(3))
    assert mode["N"].tolist()==mode["WN"].tolist()==[3]
    assert detail["multi_taxon"]==1
    with pytest.raises(ValueError,match="disjoint"):
        additions(g,sp,old,np.array([3]),tree(3))
