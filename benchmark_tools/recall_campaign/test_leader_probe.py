import numpy as np
import pytest

from leader_probe import rank_slice,verify,leaders


def test_stable_ties_duplicate_losers_empty_right_tail_and_single_query_blocks():
    sp = np.array([0,1,1,2,2,2,1,3],np.int32)
    q = np.array([0,0,0,0,0,1,1,4,5,0,0,1,5])
    t = np.array([0,2,1,4,3,6,2,0,4,6,3,6,0])
    s = np.array([99,3,3,4,2,2,3,0,-1,2,2,2,5],float)
    hits,extra = [(q[x],t[x],s[x]) for x in (slice(9),slice(9,None))]
    r = leaders(sp,hits,extra)
    assert list(r.target)==[2,4,2,0]
    for step in (1,2,3,8,10):
        v = verify(sp,hits,extra,r,step=step)
        assert (v["ranked"],v["ties"],v["duplicates"])==(4,1,2)
    r.runner_up[-1] = .1
    with pytest.raises(ValueError,match="Incorrect ranking"):
        verify(sp,hits,extra,r)
    s[10] += 1
    with pytest.raises(ValueError,match="Disagreement"):
        rank_slice(len(sp),sp,q,t,s)
