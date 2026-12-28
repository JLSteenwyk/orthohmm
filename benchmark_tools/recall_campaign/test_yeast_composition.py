from collections import Counter
from itertools import combinations_with_replacement

import pytest

import yeast_composition as y


def data():
    return [dict(first=a,second=b,**{k:0 for pair in y.MOVES.values() for k in pair})
            for a,b in combinations_with_replacement(y.BINS,2)]


def test_split_endpoints_but_not_pairs():
    rows = data()
    rows[0].update(added_tp=2,added_fp=4)
    rows[3]["added_fp"]=3
    rows[-1]["added_fp"]=5
    parts,(_,added,_) = y.recalculate(rows)
    assert parts["positive_many"]["added_fp"]==11
    assert parts["negative_one"]["added_fp"]==13
    assert added["fp"]==12 and added["tp"]==2
    assert added["crossing"]==3 and added["two_negative"]==5
    assert added["one_singleton"]==3 and added["two_singletons"]==5
    assert added["touching_negative"]==added["touching_singleton"]==8


def test_invalid_pair_type_and_missing_bin():
    rows = data()
    for row in rows[1],rows[-1]:
        row["lost_tp"]=1
        with pytest.raises(ValueError,match="pair type"):
            y.recalculate(rows)
        row["lost_tp"]=0
    with pytest.raises(ValueError,match="endpoint classes"):
        y.recalculate(rows[:-1])
    rows[0]["retained_fp"]=-1
    with pytest.raises(ValueError,match="pair type"):
        y.recalculate(rows)


def test_endpoint_changes():
    units = [{"positive":"1","full":"1","drop_pillar":"0"},
             {"positive":"0","full":"2","drop_pillar":"2"}]
    profile = dict(genes=3,phy_control_tp=2,phy_common_tp=1,phy_recovery_tp=2,
                   phy_control_fp2=3,phy_common_fp2=2,phy_recovery_fp2=4)
    single = dict(genes=1,phy_control_tp=0,phy_common_tp=0,phy_recovery_tp=0,
                  phy_control_fp2=3,phy_common_fp2=2,phy_recovery_fp2=4)
    profiles = {("1",):profile,("2",):single}
    counts = y.pillar_counts(units,profiles,"full","phy")
    a = counts["positive_many"]
    assert a["truth"]==3 and a["lost_tp"]==a["added_tp"]==1
    assert y.rates(a)["control"]==(2,1.5,y.Fraction(4,7))
    assert y.rates(a)["recovery"]==(2,2,y.Fraction(1,2))
    left = y.pillar_counts(units,profiles,"drop_pillar","phy")
    assert not left["positive_many"] and left["negative_one"]==counts["negative_one"]
    single["phy_common_fp2"]=7
    with pytest.raises(ValueError,match="common refinement"):
        y.pillar_counts(units,profiles,"full","phy")


def test_pure_composition_effect():
    # Each stratum has the same precision under both methods, but their sizes switch.
    rows = {"positive":Counter(retained_tp=3,lost_tp=9),
            "negative":Counter(retained_tp=1,retained_fp=4,added_tp=3,added_fp=12)}
    _,r = y.difference(rows)
    assert r["within"]==0
    assert r["composition"]==r["delta"]==pytest.approx(-.4)


def test_pure_within_effect_and_no_calls():
    both = Counter(retained_tp=2,removed_fp=2,added_tp=1)
    info,r = y.difference(dict.fromkeys(y.SIDES,both))
    assert info[0]["recovery_share"]==info[0]["control_share"]==.5
    assert r["composition"]==0 and r["within"]==r["delta"]==pytest.approx(1/3)
    with pytest.raises(ValueError,match="undefined"):
        y.difference({"positive":both,"negative":Counter()})

@pytest.mark.parametrize("source,field", [
    ("R1027_pairs","added_fp"), ("R1015_changes","retained_fp"),
    ("R1015_scores","fp"), ("R1016_effects","delta")])
def test_disagrees_with_margins(monkeypatch,source,field):
    raw = y.records
    def changed(k,**filters):
        rows = raw(k,**filters)
        if k==source and rows:
            rows[0][field]="1234567"
        return rows
    monkeypatch.setattr(y,"records",changed)
    monkeypatch.setattr(y,"table",lambda *args:pytest.fail("Unexpected output"))
    with pytest.raises(ValueError):
        y.run()
