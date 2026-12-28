import pytest
from tree_order_scores import compare_sets, topology_changes
from tree_order_summary import canonical, contrast


def population(calls, truth):
    tp, fp = len(truth & calls), len(calls-truth)
    return dict(tp=tp, fp=fp, fn=len(truth)-tp, precision=tp/len(calls), recall=tp/len(truth),
                f1=2*tp/(len(calls)+len(truth)), predicted_pairs=len(calls),
                coverage=1, calls=canonical(sorted(calls)))


def test_changed_calls_can_hide_behind_equal_scores():
    truth = {1, 2, 3}
    old, first, other, new = {1, 2, 4}, {1, 3, 4}, {1, 3, 5}, {2, 3, 4}
    totals = compare_sets(new, old, first, other, truth)
    base = [population(s, truth) for s in (first, old, other, new)]
    result = contrast("RT", *base, totals, dict(remaining=4))
    assert result["vs_prior_f1"] == 0 and result["remaining"] == 4
    assert result["resolved"] == result["induced"] == 1
    for bad in (dict(totals, other_added_fp=8), dict(totals, previous_lost_tp=0)):
        with pytest.raises(ValueError):
            contrast("RT", *base, bad, dict(remaining=4))
    with pytest.raises(ValueError):
        contrast("RT", *base, totals, dict(remaining=1))


def test_check_all_unchanged_tree_inputs():
    record = dict(input=["a", "b", "c"], token=[1, 2, 3], tree=["a"])
    original = dict(a=record, b=dict(record))
    current = dict(original, a=dict(record, tree=["b"]))
    target = dict(a=canonical(["b"]))
    topology_changes(original, current, target)
    for bad in (dict(current, b=dict(record, tree=["b"])), dict(current, a=dict(current["a"], token=[]))):
        with pytest.raises(ValueError):
            topology_changes(original, bad, target)
    with pytest.raises(ValueError):
        topology_changes(original, current, {})
