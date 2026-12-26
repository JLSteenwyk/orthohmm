import numpy as np
import pytest

from reference import Reference
from scores import Outcome
from substrate_limits import available,connected,substrate


def test_alternating_contacts():
    # Labels deliberately need not denote members of the group.
    a = np.array([3,3,1,2,2])
    b = np.array([3,1,1,4,2])
    c = np.array([0,1,2,2,3])
    assert list(connected(a,b))==[0,0,0,3,3]
    assert list(connected(a,b,c))==[0]*5
    assert np.array_equal(connected(c,a,b),connected(a,b,c))
    with pytest.raises(ValueError):
        connected(a,b[:-1])
    layers = dict(substrate(a,b,c,c,c))
    assert layers["closure"][0][0]==layers["closure"][0][2]
    assert all(x[0]!=x[2] for x in layers["membership_or_candidate"])


def test_ineligible_not_credited_and_fp_stays():
    r = Reference("TreeFam-A",[(0,0,1,True,0),(0,0,2,False,0),(0,0,-1,True,0),
                               (0,1,2,True,0)],np.arange(3))
    arm,comp = Outcome(r,pairs=np.array([1,2])),Outcome(r,pairs=np.array([1,5]))
    x = available(r,arm,comp,np.ones(4,bool))
    assert x["available"]==x["of_only"]==x["remaining"]==1
    assert x["unavailable_of_only"]==0
    assert x["actual"]<x["retain_f"]<x["remove_all_f"]<1
    with pytest.raises(ValueError):
        available(r,arm,comp,np.ones(3,bool))
