import pytest
import archived_check as check


def test_archived_all_attempts():
    rows = [dict(builder=arm,classification="verified",log=i,block=i//3,entered=104)
            for i,arm in enumerate(check.t.order())]
    for i,status in enumerate(("error","signal","changed")):
        rows[i].update(classification=status,entered=3)
    a,b,c = check.summarize(rows)
    assert a["verified"]==b["verified"]==c["verified"]==3
    assert (a["errors"],b["signals"],c["changed"])==(1,1,1)
    assert c["entered"]==315 and c["complete_comparisons"]==312
    with pytest.raises(ValueError,match="order"):
        list(check.summarize(rows[1:]))
    rows[0]["log"]=1
    with pytest.raises(ValueError,match="log"):
        list(check.summarize(rows))
