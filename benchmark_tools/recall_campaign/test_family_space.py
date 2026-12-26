import numpy as np
import pytest
from family_space import admissible, between, compact, edge_keys


def test_compact_after_new_core_assignment():
    labels = np.array([202,42,202,0,900])
    assert compact(labels).tolist() == [2,1,2,0,3]


def test_family_hits_in_both_directions():
    g = np.array([1,1,1,0,3])
    x,y = np.array([0,2,3,4,4]),np.array([1,3,1,3,4])
    keys = edge_keys(g,np.array([0,4,0]),np.array([3,3,4]))
    assert between(g,keys,x,y).tolist()==[2,1,0]
    with pytest.raises(ValueError):
        between(g,keys[::-1],x,y)


def test_splits_and_shattering_excluded():
    g = np.array([0,0,1,2,3,3,4])
    pre = np.array([0,1,1,2,2,2,3])
    can = np.array([0,1,1,2,2,2,3])
    assert admissible(g,pre,can,g).tolist()==[False,False,False,False,True]
