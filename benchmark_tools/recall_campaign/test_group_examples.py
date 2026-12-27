import pytest
from group_examples import check,score


def test_undercounted_forcing():
    scope = dict(cross_labels=6,joint_forced=3,components=1,proteins=6,true_retained_min=4)
    arm = dict(positives=6,negatives=3,kept_components=1,singletons=1,groups=2,prior_positive_not_called=0)
    observed = [dict(tp=6,fp=3)]
    check(scope,"all",1,arm,observed)
    for s in ("clean","four"):
        with pytest.raises(ValueError):
            check(scope,s,0,arm,observed)
    with pytest.raises(ValueError):
        check(scope,"clean",1,dict(arm,prior_positive_not_called=1),observed)


def test_axes_and_excluded_truth():
    sample = [dict(unit="u",tp=5,fp=1,fn=2)]
    labels = {("u",):dict(positive=7,cross=6)}
    assert score("VGNC",sample,labels)["precision"]==5/6
    assert score("TreeFam-A",sample,labels)["recall"]==round(7/11,8)
    labels["u",]["cross"] = 4
    with pytest.raises(ValueError):
        score("TreeFam-A",sample,labels)
