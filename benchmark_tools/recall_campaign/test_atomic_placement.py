import numpy as np
from atomic_placement import anchors,proposals,rec


def test_anchor_prefers_more_species_then_first_tied_component():
    sp=np.array([0,0,1,2,0,1])
    g=np.full(len(sp),3)
    a=np.repeat([0,2,4],2)
    core,fixed,*_=anchors(g,sp,a)
    assert core[3]==2 and np.flatnonzero(fixed).tolist()==[2,3]


def test_only_direct_preference_to_a_fixed_anchor_and_no_tied_moves():
    sp=np.array([0,1,2,0,1])
    g=np.array([2,2,2,4,4])
    atom=np.array([0,0,2,3,3])
    h=rec.Leaders(np.array([0,0,0,2,3,3]),np.array([3,4,2]),
                  np.ones(3),np.zeros(3))
    plan,r=proposals(sp,g,atom,h)
    assert r["eligible_winners"]==1 and plan["gene"].tolist()==[2]
    assert plan["target"].tolist()==[4] and plan["target_species"].tolist()==[2]
    assert plan["mutual"].tolist()==[1] and plan["support"].tolist()==[1]
    h.target[1]=1
    plan,r=proposals(sp,g,atom,h)
    assert r["ties"]==1 and not len(plan["gene"])
