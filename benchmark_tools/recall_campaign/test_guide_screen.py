import numpy as np
from guide_screen import apply,supplements,variants,BASES
from guide_quartet import FIELDS


def test_uninformative_can_abstain_and_does_not_veto():
    z = dict(a=np.array([1]),b=np.array([2]),parent=np.array([1]),
             **{k:np.zeros(1,int) for k in FIELDS})
    parts = dict(supplements(z))
    assert parts["strong_more"][0] and parts["all_majority"][0]
    assert not parts["all_affirm"][0] and not parts["strong_unanimous"][0]
    z["source"][0]=3
    labels = {r[0] for r in variants({k:z for k in (*BASES,"retained")})}
    assert len(labels)==58


def test_rollback_and_new_matching_keep_prior_within_source():
    old = np.array([0,0,1,2,3,4],np.int32)
    current = np.array([0,0,0,1,2,3],np.int32)
    sp = np.arange(6,dtype=np.int32)
    native = np.array([1,2,8],np.int64)
    z = dict(a=np.array([0,2]),b=np.array([1,3]),n=np.array([3,1]))
    left,drop,extra,joins = apply(old,current,sp,native,z,np.ones(2,bool),np.array([0]))
    assert left[0]==left[1] and left[1]!=left[2] and left[2]!=left[3] and left[4]==left[5]
    assert joins==1 and drop.tolist()==[2,8] and extra.tolist()==[29]
