import numpy as np
import pytest

from giant_forest import METHODS, contract, forest, relative


def test_uncovered_copies():
    unit = np.array([0,0,2,2,4,4])
    x,y,w = np.array([0,0,0,1]),np.array([2,3,4,4]),np.array([4.,8.,8.,2.])
    edge,score = relative(unit,x,y,w)
    assert list(edge)==[2,4]
    # To group 2: only 0 has support, 1 contributes zero, 2 and 3
    # have only the group-0 option. Group 4 is missing member 5.
    np.testing.assert_allclose(score,[.5,.5])
    x,y,w = np.r_[x,1],np.r_[y,3],np.r_[w,1.]
    _,score = relative(unit,x,y,w)
    np.testing.assert_allclose(score,[.75,.5])


def test_outside_and_oversize():
    old = np.array([0,0,0,4,4,5,5,5])
    active = np.array([1,1,1,1,1,0,0,0],bool)
    assert list(contract(old,active,np.ones(8,bool),2)) == [0,1,2,3,3,5,6,7]
    with pytest.raises(ValueError):
        contract(old,active,np.arange(8)>0,4)


def test_cap_and_order():
    graph = (np.array([0,0,1,2]),np.array([1,2,2,3]),np.array([2.,2.,1.,1.]))
    for mode in METHODS:
        for graph_ in (graph,tuple(z[::-1] for z in graph)):
            part,n = forest(mode,2,np.arange(4),graph_)
            assert list(part)==[0,0,1,1] and n==4
        part,_ = forest(mode,2,np.arange(4),tuple(z[:0] for z in graph))
        assert list(part)==list(range(4))
    with pytest.raises(ValueError):
        forest("bad",3,np.arange(4),graph)
    with pytest.raises(ValueError):
        forest("maximum",2,np.zeros(4,int),graph)


def test_contraction_skips_infeasible_and_respects_unit():
    unit = np.array([0,0,2,2,4])
    graph = np.array([0,2]),np.array([2,4]),np.array([10.,4.])
    part,_ = forest("maximum",3,unit,graph)
    assert list(part)==[0,0,1,1,1]
