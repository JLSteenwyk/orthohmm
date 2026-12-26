import numpy as np
import pytest

from context_project import partitions, policy, proposals, supported


def test_commit_whole_extension():
    # Contacts 0-1, 1-2 and 2-3. Only 0-1 and 2-3 are high. An incident
    # policy may authorize all three; the all-contact policy must reject all.
    x = np.array([0,1,2,4,6])
    y = np.array([1,2,3,5,6])
    conf = np.array([1,0,1,0,1],bool)
    hit = np.array([2,1,0,2,2])
    options = {k:v.tolist() for k,b,v in policy(x,y,7,conf,hit)}
    assert len(options)==11
    assert options["high_unit"] == [1,1,1,0,1]
    assert options["high_edge"] == options["high_both_unit"] == [0,0,0,0,1]
    assert options["both_unit"] == [0,0,0,1,1]
    assert options["one_edge"] == [0,0,0,1,1]
    with pytest.raises(ValueError):
        partitions(x,y,6)
    with pytest.raises(ValueError):
        supported(x,y,x,7,hit,True)


def test_growth_and_arms():
    g = np.array([0,0,2,3,4,4])
    regime = np.array([1,1,1,1,2,2])
    alt = np.array([1,2,15,29])
    masks = {a+"_"+b:np.ones(6,bool) for a in ["atom","source"] for b in ["identical","retains"]}
    arms = {code:(new.tolist(),add.tolist(),attrs["extensions"]) for code,new,add,attrs in
            proposals(g,np.arange(6),regime,alt,np.ones(4,bool),np.ones(4,int),masks)}
    assert len(arms)==132
    assert arms["atom.retains.small.one_edge"] == ([0,0,0,0,4,4],[1,2,15],1)
    assert arms["source.retains.combined.one_unit"][1:] == ([1,2,15,29],2)
    assert arms["atom.identical.large.both_unit"][1:] == ([],0)
    assert arms["atom.retains.large.all"][1:] == ([29],1)


def test_empty():
    x = np.array([],int)
    assert all(not len(mask) for k,b,mask in policy(x,x,3,x.astype(bool),x))
