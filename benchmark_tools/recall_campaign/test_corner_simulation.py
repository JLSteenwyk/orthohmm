"""Require actual use, intact sample size, and condition-wise protection."""
import pytest

from corner_simulation import aggregates


def data(active=True):
    return [dict(experiment="arm",stage="dev",condition="turnover" if i%2 else "control",
                 seed=i//2,added=int(active),d_tp=int(active),d_fp=0,
                 d_precision=0.0,d_recall=0.001*active,d_f1=0.0005*active)
            for i in range(98)]


def test_corner_simulation_active_and_qualified():
    strata,summary = aggregates(data(),["arm"])
    assert len(strata)==2 and summary[0]["added_tp"]==98 and summary[0]["advance"]
    _,summary = aggregates(data(),[])
    assert summary[0]["ok"] and not summary[0]["advance"]


def test_corner_simulation_no_credit_if_inactive_or_unsafe():
    strata,summary = aggregates(data(False),["arm"])
    assert not summary[0]["ok"] and not summary[0]["advance"]
    assert strata[0]["marginal"] is None
    raw = data()
    raw[0].update(d_precision=-.01,d_tp=0,d_fp=1)
    raw[1].update(d_precision=.1)
    _,summary = aggregates(raw,["arm"])
    assert not summary[0]["ok"] and summary[0]["failed"]==1


def test_corner_simulation_no_missing_or_duplicated_seed():
    raw = data()
    with pytest.raises(ValueError,match="Incomplete"):
        aggregates(raw[:-1],["arm"])
    with pytest.raises(ValueError,match="Repeated"):
        aggregates(raw+[raw[0]],["arm"])
