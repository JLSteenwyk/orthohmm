import numpy as np

from exchange_limit import maximum,feasible


def test_joint_assignment():
    # Branch A prefers X (4) over Y (3), but B needs X (3).
    assert maximum(np.array([2]*4+[3]*3+[6]*3),4)==6
    assert maximum(np.array([],np.int64),4)==0


def test_distinct_targets_and_occupancy():
    primary = np.array([0,1,2,3,4,5])
    g = np.array([0,0,2,3,4,4])
    active = np.arange(6)==0
    sp = np.array([0,65,0,65,0,65])
    roots,calls = feasible(primary,g,sp,active,np.array([2,3,4]),True)
    assert roots.sum()==1 and roots[0] and calls.tolist()==[3,8]
    for adj,occupied in (([2,4],True),([4],False)):
        roots,calls = feasible(primary,g,sp,active,np.array(adj),occupied)
        assert not roots.any() and not len(calls)
    roots,calls = feasible(primary,g,sp,active,np.array([2,4]),False)
    assert roots.sum()==1 and calls.tolist()==[2,4,8,10]
