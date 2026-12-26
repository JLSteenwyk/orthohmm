import pytest
from signed_review import summarize,events,CHOICE,SEEDS,CONDITIONS


def test_paired_marginal_precision_is_gross_and_never_net():
    data = [dict(seed=s,condition=c,experiment=tag,precision=.95,recall=.88,f1=.91,d_precision=.01,
            d_recall=.02,d_f1=.015,splits=int(tag==CHOICE),added_tp=3,added_fp=1,
            lost_tp=int(tag==CHOICE),removed_fp=8*int(tag==CHOICE),d_tp=3-int(tag==CHOICE),
            d_fp=1-8*int(tag==CHOICE)) for s in SEEDS for c in CONDITIONS for tag in ("bridge",CHOICE)]
    rows = summarize(data)
    assert len(rows)==18
    assert all(v["marginal_precision"]==.75 and v["point_gate"] for v in rows)
    assert rows[-1]["seeds"]==10 and rows[-1]["active_cases"]==20
    data[-1]["d_f1"]=-.006
    assert not summarize(data)[-1]["point_gate"]
    with pytest.raises(ValueError):
        summarize(data[1:])


def test_events():
    r=events({0,1,2,3},{0,1,4,5},{0,2,4})
    assert len(r)==6 and set(r.values())=={1}
