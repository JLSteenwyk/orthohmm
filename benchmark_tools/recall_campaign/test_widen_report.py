import pytest
from widen_report import gates


def test_active_and_each_condition_required():
    part = [dict(condition=str(i),stage=s,d_precision=.01,d_recall=.1,d_f1=.03,additions=7)
            for i in range(7) for s in ("dev","validation")]
    assert gates(part)["transfer"]
    with pytest.raises(ValueError):
        gates(part[1:])
    part[0]["d_precision"]=-1e-10
    assert not gates(part)["transfer"]
    part[0]["d_precision"]=.01
    for r in part:
        if r["stage"]=="validation":
            r["additions"]=0
    assert not gates(part)["transfer"]
