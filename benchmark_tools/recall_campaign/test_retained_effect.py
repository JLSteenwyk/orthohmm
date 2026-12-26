import numpy as np
import pytest
from retained_effect import sets,views


def test_distinct_uncertainty_and_vendor_controls():
    free = np.array([0,1,1,1],bool)
    bits = dict(keys=np.arange(4),unchanged=np.array([3,0,0,0]),a=np.array([0,1,3,7]),b=np.array([7,7,0,3]))
    votes = dict(keys=np.arange(1,4),vote=np.array([1,2,2]),other=np.array([1,0,0]))
    data = {(u,v,w):q.tolist() for u,v,w,q in sets(bits,free,votes,dict(values=np.ones((4,7))))}
    assert data["a","omit","all"]==[0]
    assert data["a","certain","leader"]==[2,3]
    assert data["union","strict","all"]==[1,3]
    assert data["intersection","certain","rbh"]==[3]
    assert data["intersection","possible","competitor"]==[1]
    with pytest.raises(ValueError):
        list(views(bits,~free))
    with pytest.raises(ValueError):
        list(views(dict(bits,b=np.array([0,0,2,7])),free))
