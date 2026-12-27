import numpy as np
import pytest
import insertion_offers as io


def encode(n,*pairs):
    return np.sort(np.array([a*n+b for a,b in pairs],np.int64))


def test_partial():
    # A 3-vertex star and the edge 3--4, distinct roots. The central vertex
    # can be joined to both guests, not merely one leaf of the star.
    old = encode(5,(0,1),(1,2),(3,4))
    groups = np.array([0,0,0,1,1],np.int32)
    space = io.Atoms(groups,old,np.arange(5))
    proposed = encode(5,(0,3),(0,4))
    rejected,info = io.proposals(space,proposed)
    assert len(rejected["keys"])==0 and info["eligible_orientations"]==1
    partial = encode(5,(1,3),(1,4))
    data,_ = io.proposals(space,partial)
    assert np.array_equal(partial,data["keys"]) and list(data["retains"])==[False]
    data,_ = io.proposals(space,np.union1d(partial,old))
    assert data["retains"].all()
    assert list(data["count"])==[2] and list(data["total"])==[6]


def test_two_way_and_duplicates():
    sp = np.arange(5)
    g = np.array([0,0,1,1,1])
    prior = encode(5,(0,1),(2,3))
    t = io.Atoms(g,prior,sp)
    extra = encode(5,(0,2),(0,3),(1,2),(1,3),(3,4))
    data,_ = io.proposals(t, extra)
    assert np.array_equal(np.unique(data["keys"]),extra)
    assert sorted(data["count"])==[1,4,4]
    assert np.array_equal(data["count"]*1<=data["total"],np.ones(3,bool))
    for bad in (extra[::-1],np.r_[extra,extra[-1]],np.array([-1]),np.array([27])):
        with pytest.raises(ValueError):
            io.proposals(t,bad)


def test_isolates():
    t = io.Atoms(np.arange(4),np.array([],np.int64),np.arange(4))
    data,info = io.proposals(t,np.array([1]))
    assert info["orientations"]==2 and list(data["count"])==[1,1]
    assert info["unique"]==1 and list(data["retains"])==[True,True]
    assert len(io.proposals(t,np.array([],np.int64))[0]["keys"])==0
