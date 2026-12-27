import numpy as np
import pytest

from branch_summary import balance,split


def test_each_history_retains_interaction_and_matches_both_sums():
    rows = split([[3,4],[3,5]],[[2,7],[4,1]],[[3,5],[3,1]])
    assert np.array_equal(rows["observed"],[4,-2])
    assert np.array_equal(rows["sampling"],[3,-.5])
    assert np.array_equal(rows["branch"],[1,-1.5])
    assert np.array_equal(rows["large_copy"],[.5,.5])
    assert np.array_equal(rows["other_branch"],[.5,-2])
    with pytest.raises(ValueError):
        split([1],[2],[3])


def test_fixed_counts_can_change_assignments():
    a = dict(present=5,other=1,pairs_sha="a")
    b = dict(a,pairs_sha="b")
    change = dict(positive_lost=1,positive_new=1,other_lost=0,other_new=0)
    balance(a,b,change)
    with pytest.raises(ValueError,match="hash"):
        balance(a,a,change)
    with pytest.raises(ValueError,match="transition"):
        balance(a,b,dict(change,positive_new=0))
