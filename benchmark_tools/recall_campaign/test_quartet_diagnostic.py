import pytest
from quartet_diagnostic import attribute,category,design


def test_no_quartet_does_not_vote():
    t={k:[0] for k in design.FIELDS}
    assert category(t,0,[1,4])=="small"
    assert category(t,0,[2,4])=="no_pair"
    t["same_split"]=[13]
    assert category(t,0,[2,4])=="same_split"
    t["tied"]=[3]
    assert category(t,0,[2,4])=="no_score"
    t["source"]=[1]
    assert category(t,0,[2,4])=="source"
    t["guide"]=[1]
    assert category(t,0,[2,4])=="even"


def test_account_each_added_pair_once():
    slots={0:["c","a"],1:["b"]}
    maps=dict(inferred={(0,1):"source"},actual={(0,1):"same_split"})
    pairs={("b","c"),("a","b")}
    assert attribute(slots,maps,pairs,{("b","c")})["source","same_split"]==dict(sources=1,tp=1,fp=1)
    with pytest.raises(ValueError,match="Unexplained"):
        attribute(slots,maps,pairs|{("a","c")},pairs)
