import numpy as np
import pytest

from terminal_decisions import separation,coverage,apply


def test_ties_and_duplicates():
    u = np.array([0,1,1,1,3])
    v = np.array([1,0,2,3,4])
    strength = np.array([60.,58.,40.,5.,5.])
    gap = separation(u,v,strength,5,np.ones(5,bool))
    assert gap[0]==pytest.approx(1/3)
    assert not (gap[1:]>0).any()
    assert not (separation(u,v,strength,5,np.zeros(5,bool))>0).any()


def test_shared_end():
    z = dict(ql=np.array([120,60,120]),pl=np.array([60,120,60]),
             full=np.array([[100,0,60,1,58,56],[100,60,120,2,58,56],[100,0,60,1,58,56]]),
             reverse=np.array([[100,0,59,2,60,57],[100,1,59,60,120,58],[100,60,120,0,60,57]]))
    a,b,end,both = coverage(z)
    assert end.all() and both.tolist()==[True,True,False]
    assert np.allclose(a,56/60) and b[0]==pytest.approx(57/60)


def test_cross_group_evidence():
    g = np.array([0,0,1,2])
    sp = np.array([0,1,2,0])
    prior = np.array([1,2])
    merged,extra = apply(g,sp,prior,np.array([0]),np.array([1]))
    assert extra.tolist()==[6] and merged.tolist()==[0,0,0,2]
    with pytest.raises(ValueError):
        apply(g,sp,prior,np.array([0]),np.array([2]))
