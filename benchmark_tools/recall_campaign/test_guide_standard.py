import numpy as np
import pytest
import guide_standard as testbed


def test_symmetrical_withdrawal_and_addition_cannot_hide_churn():
    before=np.array([1,2])
    after=np.array([3,6])
    truth=np.array([2,6])
    score,gross,keys=testbed.effect(before,truth,before,after,np.array([1,0,0,1]))
    assert (score["tp"],score["fp"],score["fn"])==(1,1,1)
    assert gross==dict(additions=2,withdrawals=2,added_tp=1,lost_tp=1)
    assert list(keys)==[3,6]


def test_cross_group_after_veto_fails():
    with pytest.raises(ValueError,match="Inconsistent families"):
        testbed.effect(np.array([1]),np.array([1,2]),np.array([],int),
                       np.array([2]),np.array([0,0,1]))


def test_preexisting_cross_calls_are_preserved_exactly():
    prior=np.array([0,0,1])
    empty=np.array([],int)
    keys=np.array([1,2])
    score,_,_=testbed.effect(keys,keys,empty,empty,prior,prior)
    assert score["tp"]==2
    with pytest.raises(ValueError,match="Inconsistent families"):
        testbed.effect(keys,keys,np.array([2]),empty,prior,prior)
    with pytest.raises(ValueError,match="Inconsistent families"):
        testbed.effect(keys,keys,empty,empty,np.zeros(3,int),prior)
