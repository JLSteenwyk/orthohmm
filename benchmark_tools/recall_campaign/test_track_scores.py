import numpy as np
import pytest
import track_scores as probe


def test_triads_are_oriented_and_within_source():
    sp = np.array([0,1,2,1,3,0])
    g = np.array([0,1,0,0,1,2])
    native = probe.encode({(0,2),(0,3),(1,4),(1,5)},6)
    pair = probe.encode({(0,1)},6)
    x = probe.triads(pair,native,g,sp)
    assert x.T.tolist()==[[0,1,2],[1,0,4]]
    assert probe.triads(pair,native[:0],g,sp).shape==(3,0)
    with pytest.raises(ValueError):
        probe.triads(pair,pair,g,sp)


def test_full_slot_accounting(monkeypatch):
    class Rank:
        def __init__(self,*args):
            pass

        def __call__(self,q,t,w):
            return np.full((len(q),1),t[0],np.int64)
    monkeypatch.setattr(probe.ranking,"Rank",Rank)
    sp = np.array([0,1,2,2,2])
    tr = np.array([[0],[1],[2]])
    pool,tag,info = probe.channels(None,sp,tr,2)
    assert info["slots"]==1 and info["exhaustive"]==3 and info["scored"]==10
    assert set(pool)=={1,2,7,8,9}
    assert tag["contiguous"].tolist()==[7]
    assert len(probe.channels(None,sp,tr,2,False)[0])==3
