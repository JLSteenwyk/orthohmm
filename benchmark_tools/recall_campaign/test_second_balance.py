import pytest

from second_balance import combine


def specimen():
    p = dict(stage="other_target",primary="0",forced="available",
             retained_tp="0",added_tp="2",lost_tp="1",missed_both="3")
    b = dict(p,primary="1",retained_tp="4",added_tp="0",lost_tp="0",missed_both="0")
    n = dict(stage="hit",primary="0",retained_fp="1",removed_fp="3",added_fp="1")
    known = dict(positive_n=10,retained_tp=4,added_tp=2,lost_tp=1,retained_fp=1,removed_fp=3,added_fp=1)
    return [p,b],[n],known,dict(references=10,supported=4),None


def test_old_and_new_misses_both_count():
    rows,r = combine(*specimen())
    assert r["fn"] == r["available"] == r["other_target"] == 4
    assert rows[1]["added_fp"] == 1 and rows[2]["added_tp"] == 2
    assert sum(row["retained_tp"] for row in rows)==4


@pytest.mark.parametrize("change",[
    dict(stage="singleton"),dict(primary="2"),dict(added_tp="3"),dict(removed_fp="-1",lost_tp="-1"),
    dict(stage="hit",forced="weak")])
def test_impossible_or_unbalanced_states_rejected(change):
    args = specimen()
    args[0][0].update(change)
    with pytest.raises(ValueError):
        combine(*args)


def test_raw_support_and_call_source_must_agree():
    args = specimen()
    links = [dict(support=tag,tp=0,fp=0,source=k) for tag in ("primary","supplement_only","neither")
             for k in ("hmm_complement","hmm_island","native_medium")]
    with pytest.raises(ValueError,match="additions"):
        combine(*args[:-1],links)
    links[4]["fp"] = 1
    links[8]["tp"] = 2
    combine(*args[:-1],links)
    with pytest.raises(ValueError):
        combine(*args[:3],dict(references=10,supported=3),links)


def test_within_species_hit_retains_denominator_not_opportunity():
    pos,neg,counts,primary,_ = specimen()
    pos[1].update(stage="represented",forced="unavailable",missed_both="2")
    counts["positive_n"] = primary["references"] = 12
    excluded = [dict(primary="1",forced="unavailable",n="2")]
    channels,r = combine(pos,neg,counts,primary,None,excluded)
    assert r["fn"] == 6 and r["within_species"] == 2 and r["primary"] == 0
    assert channels[0]["retained_tp"] == 4 and channels[0]["missed_both"] == 0
    with pytest.raises(ValueError):
        combine(pos,neg,counts,primary,None)
