import numpy as np
import pytest

import margin_capacity as mc


def test_upper_margin_attained():
    model = mc.cm.model
    tree = model.build([(-1,-1),(-1,-1),(0,1)],[0,1],[(0,1)])
    for d,l in model.TURNOVER:
        x = model.marginal(tree,d,l)[0]
        assert x[0,1] == pytest.approx(mc.maximum(d,l))
    assert .9 < min(mc.maximum(*p) for p in model.TURNOVER) < .99


def test_integrity():
    p = dict(keys=np.array([2*4+3]),active=np.array([0,0,1,1],bool),weight=np.array([.6]))
    q = dict(keys=np.array([0*4+1]),active=np.array([1,1,0,0],bool),weight=np.array([.91]))
    keys,weight,giant = mc.together(p,q,np.arange(4))
    np.testing.assert_array_equal(keys,[1,11])
    np.testing.assert_array_equal(giant,[True,False])
    np.testing.assert_allclose(weight,[.91,.6])
    with pytest.raises(ValueError,match="overlap"):
        mc.together(p,p,np.arange(4))
    with pytest.raises(ValueError,match="roster"):
        mc.together(p,q,np.zeros(4))
    with pytest.raises(ValueError,match="support"):
        mc.together(p,dict(q,weight=np.array([.99])),np.arange(4))
