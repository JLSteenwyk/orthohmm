import numpy as np
import pytest
import prior_influence as pi


def test_competitors_and_domain():
    g = np.arange(4,dtype=np.int32)
    x = np.array([0,0,1,2],np.int32)
    y = np.array([1,2,2,0],np.int32)
    h = (x,y,np.array([2.,3.,4.,3.]))
    data,metrics = pi.rebuild("seq",g,g,g,g,h)
    assert metrics["joins"]==2
    assert metrics["added"]==3
    pi.verify(data,data)
    with pytest.raises(ValueError):
        pi.verify(data,dict(data,owner=g))
    p,_ = pi.influence("seq",data,data["owner"],g,"primary")
    q,_ = pi.influence("seq",data,data["owner"],g,"targeted")
    assert len(p)==4 and len(q)==8
    for name,row in p.items():
        np.testing.assert_array_equal(row,q[name])
        np.testing.assert_array_equal(row,q[name.replace(".only",".primary")])


def test_empty():
    g = np.arange(4,dtype=np.int32)
    hits = (g,g,np.ones(4))
    data,stats = pi.rebuild("seq",g,g,g,g,hits)
    assert stats["joins"]==0 and len(data["x"])==0
    r,_ = pi.influence("seq",data,data["owner"],g,"rank1")
    np.testing.assert_array_equal(r["full.only"],g)
