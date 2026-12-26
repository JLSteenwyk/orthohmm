import numpy as np
import pytest
from widen_errors import attribute
from widen_readback import criteria,CONDITIONS
from widen_transfer import select


def test_matching_counts_distinct_error_types():
    groups = [0,0,0,1,2]
    stats = attribute(groups,[0,0,0,0,2],range(5),[0,0,1,0,1],{(0,3)})
    assert stats==dict(tp=1,within=1,between=1,joins=1,impure=1,largest=2)
    with pytest.raises(ValueError):
        attribute(groups,[0]*5,range(5),[0,0,1,0,1],{(0,3)})


def test_half_cutoff_and_conflict_veto():
    g = np.arange(4,dtype=np.int32)
    f = dict(ratio=np.array([.75,.99]),gap=np.array([.11,.4]),key=np.array([1,11]),
             score=np.ones(2),reciprocal=np.ones(2,bool))
    z = dict(k=f["key"],peak=np.array([.15,1.]),conflict=np.array([0,1]))
    new,_,pairs,n = select(g,g,f,z)
    assert n==pairs==1 and new[0]==new[1] and new[2]!=new[3]


def test_no_pooling_away_a_conditional_loss():
    panel = [dict(condition=c,seed=i,extra=1,d_tp=1,d_fp=0,precision=.95,recall=.91,f1=.92,
                  d_precision=.01,d_recall=.01,d_f1=.01) for i in range(10) for c in CONDITIONS]
    assert criteria(panel)[1]["advance"]
    panel[1]["d_precision"]=-.11
    assert not criteria(panel)[1]["advance"]
    with pytest.raises(ValueError):
        criteria(panel[1:])
