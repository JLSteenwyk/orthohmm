import numpy as np
import pytest
from rival_identity import explicit


def test_explicit_may_accept_partial_edges_not_partial_members():
    g = np.array([0,0,1,1,2])
    sp = np.array([0,1,2,3,2])
    pairs = np.array([2,3,7,8])
    z = dict(keys=np.array([4,9]),evalue=np.array([1e-9,1e-4]))
    kept,joins = explicit(g,sp,pairs,z)
    assert kept.tolist()==[3,7,8] and joins==[(0,1)]
    z["evalue"][1] = 0
    assert len(explicit(g,sp,pairs,z)[0])==0
    with pytest.raises(ValueError):
        explicit(g,sp,np.r_[pairs,4],z)
