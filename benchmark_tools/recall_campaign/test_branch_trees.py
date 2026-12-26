import numpy as np
import pytest

from branch_trees import selected


def test_branch_tree_empty_and_disjoint():
    g = np.array([0,0,2,0,3,5,3,3])
    assert selected(g,dict(A=np.array([2,29])))==[
        ((0,1,2,3),["A"]),((4,5,6,7),["A"])]
    assert not selected(g,dict(A=np.array([],np.int64)))
    with pytest.raises(ValueError,match="Multiple"):
        selected(g,dict(A=np.array([2,3])))
    with pytest.raises(ValueError,match="Invalid"):
        selected(g,dict(A=np.array([21])))
