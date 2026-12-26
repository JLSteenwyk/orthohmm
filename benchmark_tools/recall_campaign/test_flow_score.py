import numpy as np
import pytest
from flow_score import group,evidence,rec,MODES,rules


def test_minimal_membership_never_uses_prior_non_singletons():
    g=np.array([2,0,1,3,3],np.int32)
    new,n=group(g,np.array([1,7]))
    assert n==2 and len(set(new[:3]))==1 and new[-2:].tolist()==[3,3]
    with pytest.raises(ValueError,match="isolated"):
        group(g,np.array([3]))


def test_duplicate_tree_is_not_independent_corroboration():
    sp=np.array([0,1,2],np.int32)
    h=rec.Leaders(np.arange(4),np.array([1,0,0]),np.ones(3),np.zeros(3))
    arm=dict(family=np.zeros(3,int),keys=np.array([1]),tree=np.ones(1,bool),high=np.ones(1,bool))
    arms={k:arm for k in MODES}
    ev=evidence(arms,h,sp,np.empty(0,np.int64))
    assert ev["distinct"].tolist()==[1] and ev["margin"].tolist()==[[1.,1.]]
    decisions=dict(rules(ev))
    assert decisions["unanimous_all"][0] and not decisions["distinct_all"][0]
    arms["H2"]=dict(arm,family=np.ones(3,int))
    assert evidence(arms,h,sp,np.empty(0,np.int64))["distinct"].tolist()==[2]
