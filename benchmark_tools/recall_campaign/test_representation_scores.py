import pytest
from representation_scores import compare,prior_checks


def trial(kind,arm,tp,fp,pairs):
    score = dict(case="X",phase="final",seed=1,condition="X",mode="seq",arm=arm,
                 kind=kind,tp=tp,fp=fp,precision=tp/(tp+fp),recall=tp/4,f1=2*tp/(tp+fp+4))
    record = dict(raw=kind,recovery="NA",calls=tuple(sorted(pairs)),hits="same")
    return score,record,set(pairs)


def test_equality_of_metrics_does_not_establish_equality_of_labels():
    old = trial("matched","control",2,1,[0,1,2])
    new = trial("genes","control",2,1,[1,3,4])
    row = compare(old,new,{0,1,4,5},"packaging")
    assert row["dP"]==row["dR"]==row["dF"]==0
    assert row["calls"]==1 and row["hits"]==0
    assert row["added_tp"]==row["added_fp"]==row["lost_tp"]==row["lost_fp"]==1
    with pytest.raises(ValueError,match="Mismatched"):
        compare(old,new,{0,1,4,5},"recovery")


def test_check_direction_and_confidence_file_separately():
    old = trial("matched","control",2,1,[0,1,2])
    new = trial("matched","recovery",3,0,[0,1,3])
    with pytest.raises(ValueError,match="change"):
        compare(old,new,{0,1,4,5},"recovery")
    row = compare(old,new,{0,1,3,5},"recovery")
    assert row["lost_fp"]==row["added_tp"]==1 and row["added_fp"]==row["lost_tp"]==0
    same = trial("one","control",2,1,[0,1,2])
    same[1].update(raw="matched",recovery="changed")
    change = compare(old,same,{0,1,3,5},"packaging")
    assert change["changed_bytes"] and not change["calls"]
    assert prior_checks("genes",{},None,None,{})=={}
