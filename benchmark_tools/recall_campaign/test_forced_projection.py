import numpy as np
import pytest
import forced_projection as p
from test_forced_links import graph


def test_ties_competition_self_and_no_fallthrough():
    z = dict(u=np.array([0,0,1,1,2,3,5]),v=np.array([0,1,1,2,2,4,5]),
             votes=np.array([1,2,2,3,1,1,1]),implied=np.array([1,4,4,5,1,1,2]))
    assert list(np.flatnonzero(p.mutual(z,6)))==[3,5,6]
    z["votes"][1]=1
    assert list(np.flatnonzero(p.mutual(z,6)))==[0,3,5,6]
    z["implied"][1]=0
    with pytest.raises(ValueError):
        p.mutual(z,6)


def test_capacity_guard():
    rows = [dict(layer="a",scope="all",endpoint=v,max_gain=".003") for v in p.ENDPOINTS]
    assert p.opportunity(rows)==pytest.approx(.003)
    for bad in (rows[:1],rows+rows,[]):
        with pytest.raises(ValueError):
            p.opportunity(bad)


def test_controlled_assignment_and_verification():
    sp = np.array([0,2,1,3,0,2,1,3],np.int32)
    m,old = graph(sp,[1,19,37,55])
    g = np.array([0,0,1,1,2,2,2,2],np.int32)
    anchors = np.array([2,38])
    a,_ = p.f.proposals(m,np.zeros(8,bool),anchors)
    z,_,_ = p.s.inventory(m,np.zeros(8,bool),g,g,a,anchors,old,anchors,np.array([2]))
    empty = np.array([],np.int64)
    add,index = p.certify(m,old,empty,z)
    assert len(add)==6
    for name,mask in p.policies(z):
        new,extra,stats = p.projection(g,z,add,index,mask)
        assert stats["joins"]+stats["within"]==mask.sum()
        if name=="open.some":
            assert len(extra)==3 and stats["within"]==0 and stats["joins"]==1
            assert list(new)==[0]*4+[2]*4
        if name=="whole.none":
            assert stats["within"]==stats["joins"]==1 and np.array_equal(extra,add)
    with pytest.raises(ValueError):
        p.certify(m,old,np.array([2]),z)
