import numpy as np
import pytest
from paired_competitor import categorize,parse


def test_comparison_truth_order_missing_and_duplicates():
    ids = {"sp|A|name":0,"B":1,"C":2}
    sp = np.array([0,1,1])
    assert parse(["C\tA","A\tB"],ids,sp,2).tolist()==[1,2]
    for wrong in (["C\tB"],["A\tB","B\tA"],["C\tA"]):
        with pytest.raises(ValueError):
            parse(wrong,ids,sp,2)


def test_paired_causes_are_disjoint_and_do_not_impute_tree_steps_to_sequence_runs():
    v = np.arange(11)
    params = (v<9,v>0,*(v<=i for i in range(1,8)))
    phy = dict(categorize(*params,"phy"))
    np.testing.assert_array_equal(np.stack(list(phy.values()))[:,:9],np.eye(9,dtype=bool))
    seq = dict(categorize(*params,"seq"))
    assert "same_root" not in seq and "reconciliation" not in seq
    assert seq["shattered"].sum()==3
    assert sum(x.sum() for x in seq.values())==9
