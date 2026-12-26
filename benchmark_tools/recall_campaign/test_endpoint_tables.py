import pytest
from endpoint_tables import keyed,reconcile,values


def test_rank_source_has_unique_rows_and_harmonic_means():
    with pytest.raises(ValueError,match="Duplicate"):
        keyed([{"m":"test"},{"m":"test"}],"m")
    with pytest.raises(ValueError,match="Bad benchmark"):
        values(dict(precision=.9,recall=.3,f1=.6))


def test_labelled_counts_balance_gains_and_withdrawals():
    old=dict(tp=9,fp=2,fn=4,negatives="13")
    new=dict(tp=10,fp=2,fn=3,negatives="13",retained_tp=8,retained_fp=1,
             lost_tp=1,removed_fp=1,added_tp=2,added_fp=1)
    assert reconcile(old,new)==13
    with pytest.raises(ValueError,match="differences"):
        reconcile(old,dict(new,retained_tp=9))
    with pytest.raises(ValueError,match="denominators"):
        reconcile(old,dict(new,fn=2))
