import numpy as np
import pytest

from copy_slots import grouping, expand
from test_cross_corners import tree


def arrangement():
    # a and a' in taxon zero, b and b' in two. Each has the same
    # opposite-side copy pattern as its own sibling, but only a--b hits.
    sp = np.array([0,2,2,0,1,3])
    return (np.array([1]),sp,tree(2),np.zeros(6,int),np.array([5,10,16,23]),
            np.array([[1.,1.]]),np.array([.1]))


def test_copy_slots_missing_siblings_still_count_against_score():
    args = arrangement()
    values = grouping(*args)
    np.testing.assert_allclose(values[-2],[[1.,.5]])
    info,stats = expand(*args)
    assert info["keys"].tolist()==[1,2,9,15]
    assert info["direct"].tolist()==[True,False,False,False]
    assert np.all(info["witness"]==1)
    assert stats["inherited"]==3 and stats["bundles"]==1


def test_copy_slots_no_witness_or_polytomy_abstains_from_grouping():
    for which in ("empty","star"):
        args = list(arrangement())
        if which=="empty":
            args[4] = np.empty(0,np.int64)
        else:
            args[2] = np.full((5,5),4)
            np.fill_diagonal(args[2],np.arange(5))
        info,_ = expand(*args)
        assert info["keys"].tolist()==[1]


def test_copy_slots_orientation_switch_and_no_inherited_cross_root():
    args = list(arrangement())
    args[0] = np.array([1,9])
    args[-2] = np.array([[.7,.8],[1.,.9]])
    args[-1] = np.array([0.,0.])
    assert grouping(*args)[-2][0,1]==pytest.approx(np.sqrt(.8*.5))
    args[3][3] = 1
    with pytest.raises(ValueError,match="internal"):
        expand(*args)


def test_copy_slots_empty_and_unmatched_competitors():
    args = list(arrangement())
    args[4] = np.empty(0,np.int64)
    for n in (2,0):
        args[0] = np.array([1,2])[:n]
        args[-2] = np.ones((n,2))
        args[-1] = np.zeros(n)
        assert not len(expand(*args)[0]["keys"])
