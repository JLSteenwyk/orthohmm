import pytest
from comparator_panel import redistribution,reweight,OF,ENDPOINTS


def test_minimal_weighting_through_different_gaps():
    assert redistribution([-2,-3])==(None,None)
    movement,w = redistribution([.5,-.5])
    assert movement==0 and w==[.5,.5]
    movement,w = redistribution([1,-3])
    assert movement==.25 and w==[.75,.25]
    movement,w = redistribution([0,0,-1])
    assert movement==pytest.approx(1/3) and w[-1]==0
    with pytest.raises(ValueError):
        redistribution([])


def test_equal_tied_means_and_one_dataset_per_vote():
    point = {k:(float(i==0),)*3 for i,k in enumerate(ENDPOINTS)}
    rows = list(reweight({OF:point,"other":point}))
    assert len(rows)==16 and all(r["order_by_weighted_mean"]==1.5 for r in rows)
    assert all(r["f1"]==1/3 for r in rows if r["scheme"]=="dataset")
