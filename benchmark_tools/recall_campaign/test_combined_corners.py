import numpy as np
import pytest

from combined_corners import additions,select,NATIVE
from cross_corners import FEATURES


def test_overlapping_pair_ids_not_allowed_but_vertices_can_recur():
    g = np.array([0,0,0,1,1])
    new = g*0
    before = np.array([1])
    sp = np.arange(5)
    a,b = np.array([3]),np.array([2])
    assert additions(g,before,new,a,b,sp).tolist()==[2,3]
    for x,y in ((b,a),(a,a),(a,before)):
        with pytest.raises(ValueError):
            additions(g,before,new,x,y,sp)
    with pytest.raises(ValueError):
        additions(g,before,g,a,b,sp)


def test_same_corner_class_for_separate_and_joint_rules():
    f = np.zeros(3,FEATURES)
    f["key"] = [10,40,50]
    f["seed"] = [False,False,True]
    f["separate"] = [False,True,False]
    v = np.zeros((3,9),int)
    v[2,0] = 2
    method = "strong_0_plus_reciprocal"
    out = select([NATIVE,method],lambda k:dict(events=f,votes=v))
    assert out[NATIVE].tolist()==[40] and out[method].tolist()==[40,50]
