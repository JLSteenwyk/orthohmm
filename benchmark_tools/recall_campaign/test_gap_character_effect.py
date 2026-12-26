import numpy as np
from gap_character_effect import masks


def test_absence_does_not_imply_direct_or_exclusive_support():
    m=masks(np.array([[0,0,0,0,0,0],[1,0,0,0,0,1],[2,2,1,1,1,3],[3,2,1,0,0,4],[0,0,0,2,2,2]]))
    assert m["supported"].tolist()==[False,True,False,True,False]
    assert m["exclusive"].tolist()==m["consensus"].tolist()==[False,False,False,True,False]
    assert m["majority"].tolist()==[True,True,True,True,False]
    assert np.array_equal(m["opposition"],~m["veto"])
    assert np.array_equal(m["opposing_excess"],~m["majority"])
