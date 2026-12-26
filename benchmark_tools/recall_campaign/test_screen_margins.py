import numpy as np
import pytest

import screen_margins as sm


def test_different_contact_coverage():
    g = np.array([0,1,0,2,2,1,1])
    x,y = np.array([0,2,2,0,3,4,4]),np.array([1,5,6,3,1,5,6])
    np.testing.assert_array_equal(sm.all_covered(g,x,y),[1,1,1,0,1,1,1])
    np.testing.assert_array_equal(sm.all_covered(g,y,x),[1,1,1,0,1,1,1])
    assert not len(sm.all_covered(g,x[:0],y[:0]))
    with pytest.raises(ValueError):
        sm.all_covered(g,x,x)


def test_capture_old_native_links():
    g = np.array([0,0,1,1,2])
    prior,signal = np.array([1,13]),np.array([1,2,4])
    bits = sm.old_supported(g,prior,signal)
    np.testing.assert_array_equal(bits,[1,1,0,0,1])
    data = {s:(new,add) for s,new,add,_ in sm.proposals(g,np.array([2,4,8]),np.array([.94,.66,.55]),
              np.array([True,True,False]),np.array([2,0,1]),bits)}
    assert len(data)==40
    assert list(data["50.none.retained"][1])==[4]
    assert list(data["50.none.covered"][1])==[2,8]
    assert not len(data["90.both.covered"][1])
    assert list(data["90.both.all"][1])==[2]
    assert not len(data["90.both.within"][1])


def test_opportunity_gate():
    table = [dict(domain="combined",threshold="0.5",endpoint=key,max_gain=.0021,further_added=0)
             for key in sm.ENDPOINTS]
    assert sm.permitted(table,False) and not sm.permitted(table,True)
    table[0]["further_added"]=1
    assert sm.permitted(table,True)
    table[0]["max_gain"]=0
    assert not sm.permitted(table,True)
    with pytest.raises(ValueError):
        sm.permitted(table[1:],False)
