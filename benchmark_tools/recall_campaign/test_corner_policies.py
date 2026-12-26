import numpy as np
import pytest
from cross_corners import FEATURES
from corner_policies import policies,replicated


def test_the_two_child_clades_must_remain_intact():
    a = np.array([[0,0,0,0],[1,1,-1,-1],[1,-1,0,0]])
    b = np.array([[0,0,0,0],[1,-1,1,-1],[-1,1,0,0]])
    assert replicated(a,[-a,b]).tolist()==[0,1,2]


def test_path_cannot_vouch_for_itself():
    f = np.zeros(3,FEATURES)
    f["key"] = [14,16,20]
    f["seed"] = [True,True,False]
    f["separate"] = [False,False,True]
    f["paths"] = [0,2,2]
    f["possible"] = [0,4,3]
    f["lca"] = [0,1,1]
    v = np.zeros((3,9),int)
    v[:2,0] = 2
    data = dict(events=f,votes=v)
    cases = list(policies("unique",data,np.array([8,6])))
    assert len(cases)==len(dict(cases))==99
    x = dict(cases)
    assert x["unique_0_plus_seed_parallel"].tolist()==[16,20]
    assert x["unique_6_alone_reciprocal"].tolist()==[14,16]
    assert x["unique_8_plus_reciprocal"].tolist()==[14]
    v[1,0] = 1
    with pytest.raises(ValueError):
        list(policies("unique",data))
