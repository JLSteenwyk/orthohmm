import numpy as np
from orthohmm.recovery_evidence import leaders
from teacher_evidence import domains,pairs,describe,NAMES


def test_shattered_parents_and_mixed_candidates_never_teach():
    pre=np.array([0,0,0,0,1,1,1,1,2,2,2,3,4,4,4])
    can=np.array([0,0,0,0,1,1,1,2,3,3,3,3,4,5,6])
    sp=np.array([0,0,1,2,0,0,1,2,0,0,1,2,0,1,1])
    teacher,target=domains(pre,can,sp)
    assert np.flatnonzero(teacher).tolist()==[0,1,2,3]
    assert np.flatnonzero(target).tolist()==[7,12,13,14]
    assert not (set(pre[teacher])&set(pre[target]))


def test_scores_are_symmetric_when_only_one_leader_matches():
    sp=np.array([0,0,1,2],np.int32)
    lengths=np.array([40,60,55,20])
    h=leaders(sp,(np.array([0,0,0,1,2,2,3]),np.array([2,1,3,2,1,3,0]),np.arange(1.,8.)))
    keys=pairs(np.zeros(4,np.int32),np.arange(4),sp,np.zeros(4,bool),np.ones(4,bool),h)
    lca=np.array([[0,3,4,3,4],[3,1,4,3,4],[4,4,2,4,4],[3,3,4,3,4],[4]*5],np.int32)
    x=describe(keys,sp,h,lengths,lca)
    y=describe(keys%4*4+keys//4,sp,h,lengths,lca)
    assert keys.tolist()==[2,3,6,11]
    assert x.shape==(4,len(NAMES)) and np.isfinite(x).all()
    assert x[0,0]==0 and x[0,1]==1 and x[2,0]==1
    np.testing.assert_allclose(x,y,rtol=0,atol=0)
