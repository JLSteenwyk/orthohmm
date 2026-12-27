import numpy as np
import pytest

import sync_conflict as sc


def checked(sp,g,anchors,last=None):
    src = sc.reach.sources(sp,g,g,g)
    n = len(sp)
    keys = lambda pairs: np.array(sorted(n*x+y for x,y in pairs),np.int64)
    initial = sc.anchor_input(sp,g,keys(anchors))
    current = sc.matrix(sp,keys(anchors if last is None else last))
    raw = sc.reach.sync.encode(sp,initial[0],initial[0],current,0 if last is None else 1)
    return sc.conflict(sp,src,raw,initial)


def test_outside_and_distinct_partner():
    sp = np.array([0,0,1,2,2,1],np.int32)
    g = np.array([0,0,1,2,3,4],np.int32)
    # 0-2 is opposed by 1-5 (1 is in source 0); 0-3 and 2-4 disagree.
    c = checked(sp,g,[(0,2),(0,3),(1,5),(2,4)])
    i, = np.flatnonzero((c["x"]==0)&(c["y"]==1))
    assert c["initial_out"][i]==c["current_out"][i]==1
    assert c["initial_clash"][i]==c["current_clash"][i]==1
    assert not any(mask[i] for mask in sc.guards(c).values())


def test_anchor_slots_against_proposed_layer():
    sp = np.arange(4,dtype=np.int32)
    g = sp.copy()
    pairs = [(0,2),(0,3),(1,2),(1,3)]
    c = checked(sp,g,pairs,pairs+[(0,1)])
    i, = np.flatnonzero((c["x"]==0)&(c["y"]==1))
    assert c["new"][i]==1 and c["initial_common"][i]==2 and c["initial_in"][i]==0
    assert all(mask[i] for mask in sc.guards(c).values())
    assert not len(checked(sp,g,[])["best"])


def test_reject_duplicate_slot():
    with pytest.raises(ValueError,match="Conflicting"):
        sc.matrix(np.array([0,1,1],np.int32),np.array([1,2]))
