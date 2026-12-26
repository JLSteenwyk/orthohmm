import pytest
import order_review as test


def test_true_absences_and_sampling_do_not_change_universe():
    owners = {"A":0,"B":1,"C":1,"D":2}
    goal = {("A","B"),("A","C")}
    a = {("A","B"),("A","D")}
    b = {("A","C"),("A","D"),("B","D")}
    counts = test.counts(a,goal,owners)
    assert counts["fpr"]==1/3 and counts["fnr"]==.5
    assert counts["coverage"]==.75 and counts["f1"]==.5
    assert test.delta(a,b,goal)==dict(retained_tp=0,retained_fp=1,added_tp=1,added_fp=1,
                                     lost_tp=1,removed_fp=0)
    assert test.restrict(a,{"A":0,"B":1})=={("A","B")}


def test_matched_scope_not_full_denominator():
    reference = {("A","B")}
    owners = {"A":0,"B":1,"C":2}
    keys = {("sparse12","plain","phy","control"):reference,
            ("shared12","plain","phy","control"):reference|{("A","C")}}
    scores = {k:test.counts(v,reference,owners) for k,v in keys.items()}
    refs = {k:(reference,owners) for k in ("sparse12","shared12")}
    _,changes = test.contrasts(keys,scores,refs,9)
    assert len(changes)==1 and changes[0]["effect"]=="sampling"
    assert changes[0]["added_fp"]==1 and changes[0]["d_precision"]==-.5
    with pytest.raises(ValueError):
        test.summary(changes*2)
    refs["shared12"] = (reference,{"D":3,**owners})
    with pytest.raises(ValueError):
        test.contrasts(keys,scores,refs,9)
