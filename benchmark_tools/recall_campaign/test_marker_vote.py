import numpy as np
import pytest
from marker_vote import winners,combine,inside


def test_family_only_changes_to_repeated_whole_outcome():
    votes = np.zeros((9,4),np.int8)
    votes[1:6,0] = 1
    votes[3:,1] = 3
    votes[1:,2] = 1
    votes[1:5,3] = 1
    votes[5:,3] = 5
    assert winners(votes,5).tolist()==[1,3,1,0]
    assert winners(votes,6).tolist()==[0,3,1,0]
    assert winners(votes,8).tolist()==[0,0,1,0]
    with pytest.raises(ValueError):
        winners(votes,4)


def test_cannot_cherry_pick_calls_inside_outcomes():
    can = np.array([0,0,1,1])
    a = dict(base=can*2,raw=np.array([1,11]),groups=can,keys=np.array([1]))
    b = dict(base=np.arange(4),raw=np.empty(0,np.int64))
    c = dict(raw=np.array([1,2,11]))
    g,k = combine(np.array([1,0]),can,[a,b])
    assert g.tolist()==[0,1,2,2] and k.tolist()==[11]
    keys,n = inside(a,[a,b,c,c])
    assert keys.tolist()==[11] and n.tolist()==[2]
    with pytest.raises(ValueError):
        combine(np.array([0,0]),can,[dict(a,raw=c["raw"])])
