from itertools import product
import numpy as np
import pytest
from widen_fragments import links


def test_nonmatching_cross_products_and_identical_nominees():
    g = np.array([1,0,3,2,1,0],np.int32)
    sp = np.arange(len(g))
    f = dict(key=np.array([1,1,2,3,8,15]),gap=np.array([.3,.4,.1,-1,0,-.5]))
    chosen,pairs = links(g,sp,f)
    assert list(chosen)==[1,2]
    assert set(pairs)=={min(a,b)*len(g)+max(a,b) for a,b in product([1,5],[0,4,3])}
    sp[0]=sp[5]
    with pytest.raises(ValueError):
        links(g,sp,f)
