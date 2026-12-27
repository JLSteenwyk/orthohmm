import numpy as np
import pytest

import tree_projection as q

t = q.t


def test_all_channels_and_guard():
    sp = np.arange(4)
    a,b,c = np.array([1,2,7]),np.array([1,7]),np.array([2,3,7])
    assert list(t.candidates(sp,(a,b,c))[-1])==[1,2,7]
    with pytest.raises(ValueError):
        t.candidates(sp,(a,b,b[::-1]))
    with pytest.raises(ValueError):
        t.candidates(sp,(a,b))
    with pytest.raises(ValueError):
        t.contacts(np.array([0,1,1]),np.array([1,2]))


def test_rival_outside_but_not_within():
    sp = np.array([0,1,1,0])
    hits = t.contacts(sp,np.array([2,7]))
    idx = np.array([0,0])
    keys = np.array([1,2])
    for g,a,b in (([0,1,2,3],1,1),([0,1,1,3],1,0),([0,1,1,0],0,0)):
        counts = t.rival_counts(hits,np.array(g),sp,keys,idx,2)
        assert list(counts["rival"])==[a,0] and list(counts["both"])==[b,0]


def test_masks_without_inferred_support():
    row = dict(u=np.array([0,1]),v=np.array([0,2]),intact=np.array([False,True]),
               overlap=np.array([True,False]),anchored=np.array([1,0]),
               rival=np.array([1,0]),both=np.array([0,0]))
    obs = dict(q.policies(row))
    assert len(obs)==18
    assert list(obs["intact.weak_confirmed"])==[True,False]
    assert list(obs["open.confirmed"])==[False,False]
    assert list(obs["disjoint.clean"])==[False,True]
