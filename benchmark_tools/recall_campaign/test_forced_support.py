import numpy as np
import pytest
import forced_support as s
from test_forced_links import graph


def test_counts_and_empties():
    keys = np.array([1,2,7,11,2])
    lengths = np.array([4,1])
    assert list(s.touched(keys,lengths,4))==[4,2]
    assert list(s.total(keys,lengths))==[21,2]
    assert not len(s.total(keys[:0],lengths[:0]))
    with pytest.raises(ValueError):
        s.total(keys,np.array([3,2,0]))
    with pytest.raises(ValueError):
        s.total(keys,np.array([3,1]))


def test_assertions_and_manual_evidence():
    m,old = graph(np.arange(4,dtype=np.int32),[2,7])
    dirty = np.zeros(4,bool)
    g = np.array([1,0,1,0],np.int32)
    anchors = np.array([1,3])
    p,_ = s.f.proposals(m,dirty,anchors)
    args = m,dirty,g,g,p
    z,keys,offers = s.inventory(*args,anchors,old,anchors,np.array([3,6]))
    assert list(keys)==[1,3,6] and list(offers)==[0,0,0]
    assert z["participants"][0]==4 and z["members"][0]==4
    assert z["tree"][0]==2 and z["confirmed"][0]==1
    assert z["anchored"][0]==2 and z["explained"][0]==3
    assert z["u"][0]==0 and z["v"][0]==1
    flags = {k for k,yes in s.scopes(z).items() if yes[0]}
    assert flags=={"all","intact","complete","supported","corroborated","explained","disjoint"}
    with pytest.raises(ValueError,match="assertion"):
        s.inventory(*args,anchors[:1],old,anchors,np.array([3]))
    with pytest.raises(ValueError,match="native"):
        s.inventory(*args,anchors,np.sort(np.r_[old,1]),anchors,np.array([6]))


def test_within_and_different_partitions():
    m,old = graph(np.arange(4,dtype=np.int32),[2])
    dirty = np.zeros(4,bool)
    g = np.array([0,0,0,1],np.int32)
    anchors = np.array([1,3])
    p,_ = s.f.proposals(m,dirty,anchors)
    z,keys,offers = s.inventory(m,dirty,g,np.array([0,0,0,0]),p,anchors,old,anchors,old)
    assert list(z["participants"])==[3,2]
    assert list(z["members"])==[3,4]
    assert list(s.scopes(z)["intact"])==[True,False]
    assert list(s.scopes(z)["within"])==[True,False]
    assert list(s.scopes(z)["complete"])==[True,False]
