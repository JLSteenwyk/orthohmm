import numpy as np
from order_trace import movement,loss_map


def test_gain_is_not_net_change():
    assert movement(np.array([1,0,1],bool),np.array([1,1,0],bool))==dict(
        plain=2,moved=2,retained=1,lost=1,gained=1)


def test_direct_and_indirect_opportunities_are_separate():
    z=np.array([False,True,True,True])
    d=dict(hmm_full=z,hit=np.arange(4)>1,edge=np.arange(4)!=2,
           candidate=np.array([True,False,False,True]))
    losses=loss_map(d,np.ones(4,bool))
    assert losses["outside_score_candidate"]==1
    assert losses["outside_prefilter_no_candidate"]==1
    assert losses["not_edge_no_candidate"]==1
    assert losses["direct_edge_candidate"]==1
    assert sum(losses.values())==4
