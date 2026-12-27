import numpy as np
import pytest

import witness_check as check
import witness_effects as report
import witness_model as method


def test_turnover():
    old = np.array([1,5,9,10,16])
    new = np.array([2,5,9])
    row = check.compare(old,new)
    report.crosscheck(5,3,row)
    assert row["only_before"]==3 and row["only_after"]==1 and row["joint"]==2
    for k in ("before","joint","only_before","only_after","after"):
        with pytest.raises(ValueError):
            report.crosscheck(5,3,dict(row,**{k:row[k]+1}))


def inputs():
    prior = dict(proposals="30",occupied="20",old_calls="100",old_groups="12")
    control = {("slots",):dict(prior,added="10",additions="f"),("vacant",):dict(added=4)}
    audit,steps,overlap = {},[],{}
    for label,n in zip(report.ORDER,[8,7,6,5,1,2,1,4],strict=True):
        audit[label,] = dict(prior,added=str(n),calls=str(n+100),within=0,between=n,
                             direct="8",vacant="10",vacancy="f",witnesses="s")
        if label.startswith("pruned_"):
            original = audit[label[7:],]
            lost = int(original["added"])-n
            steps.extend([dict(rule=label,step=s,path=q,triple=0,both=0,remaining=n)
                          for s,q in [(1,lost),(2,0)]])
            overlap[label,] = check.compare(np.arange(4),np.arange(1,n+1))
    return audit,control,steps,overlap


def test_trace_allows_changes_in_both_directions_after_pruning():
    assert method.RULES==report.ORDER
    lengths = report.histories(*inputs())
    assert list(lengths.values())==[0]*4+[2]*4


@pytest.mark.parametrize("bad",["missing","not_nested","wrong_prior","wrong_count","empty"])
def test_invalid_steps(bad):
    audit,control,steps,overlap = inputs()
    if bad=="missing":
        overlap.pop(("pruned_clear",))
    if bad=="not_nested":
        audit["clear",].update(added=9,calls=109,between=9)
    if bad=="wrong_prior":
        control["slots",]["old_calls"]="99"
    if bad=="wrong_count":
        steps[-1]["remaining"]=2
    if bad=="empty":
        steps = []
    with pytest.raises(ValueError):
        report.histories(audit,control,steps,overlap)
