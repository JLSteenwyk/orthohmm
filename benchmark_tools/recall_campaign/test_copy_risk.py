import numpy as np

from orthohmm import recovery_evidence as rec
from copy_risk import alternatives,features


def test_multicopy_requires_two_separate_components():
    g=np.array([0,0,1,1,2,3,3,4,5,6],np.int32)
    joined=np.array([0,0,0,0,0,3,3,3,6,6],np.int32)
    active=np.arange(10)>=8
    sp=np.array([0,0,1,1,2,0,0,1,1,2],np.int32)
    h=rec.leaders(sp,([0,0,8],[2,4,9],[10.,20.,30.]))
    new=dict(alternatives(g,joined,active,sp,h))
    assert np.array_equal(new["unrestricted"],joined)
    assert list(new["two_multicopy"])==[0,0,1,1,2,3,3,3,6,6]
    assert list(new["any_multicopy"])==[0,0,1,1,2,3,3,4,6,6]


def test_internal_external_and_shadow_votes():
    g=np.array([0,1,2,3,4],np.int32)
    joined=np.array([0,0,2,3,4],np.int32)
    sp=np.array([0,1,1,0,2],np.int32)
    h=rec.leaders(sp,([0,0,0,1],[2,3,4,0],[10.,20.,30.,40.]))
    changed,dup,v=features(g,joined,np.zeros(5,bool),sp,h)
    assert changed.tolist()==[True,True,False,False,False]
    assert not dup.any()
    assert v[0].tolist()==[2,1,1,1,1,0,0]
    assert not v[1:].any()
    guarded=dict(alternatives(g,joined,np.zeros(5,bool),sp,h))
    assert np.array_equal(guarded["winner_conflict"],g)
    assert np.array_equal(guarded["two_multicopy"],joined)
