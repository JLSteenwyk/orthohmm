import numpy as np
import pytest
from stable_events import consistency,events,replicated


def test_support_must_be_same_solver_for_whole_node():
    z = dict(source=np.array([1,1,1,2,2]),event=np.array([0,0,1,0,0]))
    idx,masks = consistency(z,np.array([1,0,1,1,1],bool),np.array([0,1,1,1,0],bool))
    assert idx.tolist()==[0,0,1,2,2]
    assert masks["pair_either"].all()
    assert masks["event_either"].tolist()==[False,False,True,True,True]
    assert masks["event_both"].tolist()==[False,False,True,False,False]
    assert not np.any(masks["event_both"]&~masks["pair_both"])


def test_interleaved_and_empty_events():
    assert replicated(np.array([1,0,1,0]),np.array([0,1,1,1],bool)).tolist()==[False,True,False,True]
    assert len(replicated(np.array([],int),np.array([],bool)))==0


def test_inconsistent_nodes_rejected():
    with pytest.raises(ValueError):
        events(np.array([-1]),np.array([1]))
    with pytest.raises(OverflowError):
        events(np.array([2**62]),np.array([2]))
    with pytest.raises(ValueError):
        replicated(np.array([1]),np.array([1]))
