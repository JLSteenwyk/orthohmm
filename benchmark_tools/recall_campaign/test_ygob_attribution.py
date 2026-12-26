import pytest
from ygob_attribution import contributions, concentration


def test_contributions_separate_parent_and_source():
    rows = [dict(genes=g, recovery_family="same", source_family=s, evidence="complement")
            for s,g in (("first", "a,b"), ("second", "c"))]
    pillars = dict(a=1,b=2,c=1)
    summary = list(concentration(contributions([("a","c"),("b","c")], rows, pillars)))
    assert summary[0]["mixed"] == summary[0]["for_half_errors"] == 1
    assert summary[1]["marginal_precision"] == .5
    with pytest.raises(ValueError):
        contributions([("a","b")], rows, pillars)
