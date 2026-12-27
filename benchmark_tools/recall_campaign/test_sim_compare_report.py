import pytest
from sim_compare_audit import overlap
from sim_compare_report import events,counts


def test_independent_overlap_and_missing_calls():
    record = overlap({1,2,3,4,5},{1,4,9},{1,2,3},{1,2,4,5,7,8})
    assert events(record,0,5)==(2,1,3)
    assert events(record,1,5)==(3,0,2)
    assert events(record,2,5)==(4,2,1)
    with pytest.raises(ValueError):
        events(record,0,7)
    record["true_000"] = -1
    with pytest.raises(ValueError):
        events(record,1,5)


def test_metrics_checked_against_complete_cross_species_universe():
    record = overlap({1,2,3},{1,2,4},{1,2,4},{1,2,4})
    score = dict(tp=2,fp=1,fn=1,eligible_true_pairs=3,cross_species=10,precision=2/3,
        recall=2/3,f1=2/3,predicted_pairs=3,false_positive_rate=1/7,false_negative_rate=1/3)
    assert counts([score]*3,record)==record
    score["cross_species"] = 11
    with pytest.raises(ValueError):
        counts([score]*3,record)
