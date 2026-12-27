import pytest

from filter_limits import directed,movements,paired,treatment


def test_direct_support_is_unordered_and_cross_species():
    owners = dict(a=0,b=1,c=0)
    assert directed({("a","b"),("b","a"),("a","c")},owners)=={("a","b")}


def test_mediated_calls():
    z = movements({1,2,3,7},{1,4,5,6,7,8},{1,6},{1,2,5,6,8},{1,3,4,5,6})
    assert z["added_tp"]==3 and z["removed_fp"]==1 and z["retained_fp"]==1
    assert z["added_also_new_direct"]==z["added_despite_no_direct"]==z["added_previously_direct"]==1
    assert z["eligible_new_direct_true"]==1 and z["new_direct_false"]==2
    with pytest.raises(ValueError,match="nested"):
        movements(set(),set(),{1},{2},{1})


def test_preserve_hits_even_with_missing_calls():
    def row(score):
        return dict(candidates=5),None,{(1,2):score},{(1,2)},set()
    data = dict(base=row(2.0),one=row(2.0),all=row(2.0))
    assert not list(paired(data,{}))
    with pytest.raises(ValueError,match="nested"):
        list(paired(dict(data,all=row(2.1)),{}))


def test_abstention_is_not_zero_precision():
    cost = dict(candidates=4,hits=3,cpu_s=2.,wall_s=3.,direct_tp=2,direct_fp=1,max_process_kib=10)
    a = dict(status="complete",precision=1.,recall=.5,f1=2/3,coverage=.8,rss_gib=1,**cost)
    b = dict(status="no_connected_markers",**cost)
    x = treatment([a,b])
    assert x["precision"]==1. and x["attempt_recall"]==.25 and x["attempt_f1"]==1/3
    assert x["complete"]==1 and x["all_cpu_s"]==4
    y = treatment([b])
    assert y["attempt_f1"]==0 and y["precision"] is None
