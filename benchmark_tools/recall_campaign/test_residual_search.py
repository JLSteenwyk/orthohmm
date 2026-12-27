from types import SimpleNamespace

import numpy as np
import pytest

import residual_search as rs


def test_same_direction():
    # A good score and sufficient usable seeds in DIFFERENT directions
    # do not mean that a candidate would qualify.
    n = 6
    t = dict(rank=[1,101,0,0,0,0,0,0,0,0,2,0],found=[1]+[0]*11,
             evalue=[1.e-5]*5+[.0001]*7, usable=[4,4,4,2,1,1]+[5]*6,
             shared=[4,4,4,4,2,2]+[7]*6,other_rank=[0,1,2,101,6,0]+[0]*5+[1],
             other_budget=[0,0,1,3,6,0]+[0]*5+[1])
    t = {k:np.array(v) for k,v in t.items()}
    mask,which = rs.paired_flags(t,np.arange(n),n)
    assert np.array_equal(np.array(list(which.values())),np.eye(n,dtype=bool))
    assert list(mask["matched_cap"])==[False,False,False,False,True,True]
    assert list(mask["diamond_only"])==[False]+[True]*5
    assert list(mask["no_capacity"])==[True,True,False,False,False,False]
    t["found"][3]=1
    with pytest.raises(ValueError):
        rs.paired_flags(t,np.arange(n),n)


def test_contingency():
    a = SimpleNamespace(tp=np.array([True,True,False,False]))
    b = SimpleNamespace(tp=np.array([False,True,True,False]))
    r = SimpleNamespace(positive=np.ones(4,bool))
    checks = dict(retained_tp=1,added_tp=1,lost_tp=1,both_missed=1)
    parts = dict(rs.masks(r,a,b,checks))
    assert list(np.flatnonzero(parts["orthofinder_only"]))==[2]
    checks["added_tp"]=2
    with pytest.raises(ValueError):
        list(rs.masks(r,a,b,checks))
