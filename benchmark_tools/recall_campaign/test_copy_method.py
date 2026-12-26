import numpy as np
from copy_method import blocked_roots,protect,roster


def test_cross_root_native_calls_protect_whole_proposals():
    g = np.array([0,0,2,3,4,5,6],np.int32)
    blocked,ordinary = blocked_roots(g,np.array([1,2]))
    assert blocked.tolist()==[True,False,True,False,False,False,False]
    assert ordinary.tolist()==[1]
    calls = np.array([1*7+3,3*7+4,5*7+6])
    assert protect(g,blocked,calls).tolist()==[41]


def test_roster_requires_recovered_context_and_intact_sources():
    g = np.array([0,0,2,3,4,4,6,7])
    sp = np.array([0,1,2,1,0,1,2,1])
    active = np.ones(8,bool)
    part = np.array([0,0,0,3,3,4,6,6])
    assert roster(g,active,part,sp)==[((0,1,2),["H2"])]
    active[0] = False
    assert not roster(g,active,part,sp)
