import numpy as np
from teacher_votes import between,rival,proposals


def test_rivals_are_two_sided_and_equal_scores_veto():
    sp=np.array([0,1,1,0,2])
    a,b=np.array([0,0,1,1]),np.array([1,2,3,4])
    value=np.array([.9,.9,.5,.8])
    other=rival(a,b,sp,value)
    np.testing.assert_allclose(other,[.9,.9,.9,0.])
    assert not rival(a[:0],b[:0],sp,value[:0]).size


def test_even_a_low_scoring_observation_can_veto_a_join():
    g=np.array([1,2,2,1])
    a,b=np.array([0,2]),np.array([1,3])
    i,c=between(a,b,g)
    hits=proposals(np.array([.9,.1]),np.array([.7,-.5]),i,c,.8)
    assert hits["best"].tolist()==[True,False]
    assert not any(hits["veto"]) and not any(hits["no_opposition"])
