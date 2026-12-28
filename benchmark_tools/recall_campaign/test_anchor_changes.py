from fractions import Fraction as F

import pytest

import anchor_changes as c
import anchor_units


def data():
    refs = [({"a","b","c"},set()),({"d","e"},set())]
    old = {"a":(2,1,3),"b":(2,1,3),"c":(1,0,1),"d":(2,1,3),"e":(2,1,3)}
    new = {"a":(3,0,4),"b":(3,0,4),"c":(3,0,4),"d":(2,2,4),"e":(2,2,4)}
    return anchor_units.joint("model",refs,old,new)


def test_exact_interpretation():
    rows = c.parse(data(),{1:3,2:2})
    before,after,total,detail = c.account(rows,False)
    assert before==dict(pair_precision=F(1,3),pair_recall=F(3,5),precision=F(11,15),recall=F(11,15))
    assert after==dict(pair_precision=F(5,13),pair_recall=1,precision=F(4,5),recall=1)
    assert total["anchors"]==5 and total["purity_gained"]==total["purity_lost"]==2
    assert total["new_singletons"]==0 and total["old_singletons"]==1
    assert detail["same","higher"]["via_false"]==-F(4,39)
    assert detail["higher","lower"]["via_false"]==F(2,39)
    assert detail["higher","same"]["via_true"]==F(2,39)
    assert detail["higher","lower"]["via_true"]==F(2,39)
    assert len(detail)==9 and detail["same","same"]["anchors"]==0
    omitted,ref,_,_ = c.account(rows,True)
    assert ref==after and omitted["pair_precision"]==before["pair_precision"]
    assert omitted["precision"]==F(2,3) and omitted["recall"]==F(4,5)


def test_no_credit_for_an_unassigned_family():
    scores = c.rates([(1,3,3,(1,0,1),(1,0,2))],3,True)
    assert scores==[(0,0,0,0)]
    with pytest.raises(ValueError,match="denominator"):
        c.account([(1,3,3,(1,0,1),(1,0,2))],True)


@pytest.mark.parametrize("record",[
    dict(old_hit=4),dict(new_out=-1),dict(old_size=0),dict(old_hit=0),
    dict(n=1),dict(count=0),dict(unit=2),dict(count=2),
])
def test_invalid(record):
    a = data()
    a[0].update(record)
    with pytest.raises(ValueError):
        c.parse(a,{1:3,2:2})


def test_mismatched_joint_frequencies():
    rows = c.parse(data(),{1:3,2:2})
    with pytest.raises(ValueError,match="Input binding"):
        c.validate("OrthoHMM2-Phy",rows)
    with pytest.raises(ValueError,match="Unpaired"):
        c.parse(data()+data(),{1:3,2:2})
