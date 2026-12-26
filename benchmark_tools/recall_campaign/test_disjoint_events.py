import numpy as np
import pytest
from disjoint_events import check,align_gate


def test_disjoint_native_recovery_cannot_move_groups_or_repeat_calls():
    g = np.array([0,0,2,2])
    x = np.array([2])
    y = np.array([1,11])
    args = g,np.zeros(4),np.arange(4)
    assert check(*args,x[:0],x,y).tolist()==[1,2,11]
    for native,a,b in ((x,x,y),(x[:0],y,x),(x[:0],x,x),(y,x,y)):
        with pytest.raises(ValueError):
            check(*args,native,a,b)


def test_alignment_ties_and_stronger_conflicts_abstain():
    values = np.array([[.3,.1,0,0],[.3,0,0,0],[.4,.2,0,.1],[.4,.2,0,-.1]])
    assert align_gate(values,np.array([0,0,0,1])).tolist()==[True,False,False,False]
