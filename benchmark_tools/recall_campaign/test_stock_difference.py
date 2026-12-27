import pytest

from stock_difference import differences


def test_only_the_two_observed_differences_are_allowed():
    a = dict(recovery_family_links=5,recovery_significant_hits=10,recovery_candidates=34,singletons=0)
    b = dict(a,recovery_family_links=4,recovery_significant_hits=9,singletons=3)
    doc = dict(status="complete",metadata=dict(family_recovery=True))
    current = dict(doc,counts=b)
    before = dict(doc,counts=a)
    assert [r["delta"] for r in differences(before,current,dict(singletons=3))]==[0,-1,-1]
    for change in (dict(recovery_significant_hits=10),dict(recovery_candidates=35),dict(other=0)):
        with pytest.raises(ValueError):
            differences(before,dict(doc,counts=dict(b,**change)),dict(singletons=3))
    with pytest.raises(ValueError):
        differences(before,current,dict(singletons=0))
