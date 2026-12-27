import pytest

from recovery_crosscheck import verify


def test_crosscheck_requires_scalar_and_ordered_agreement():
    common = dict(first="13",second="7",final="sorted",same="5",different="0",
                  memory_matches_primary="True",supplement="abc",primary="def",conflicts="[]")
    cold = dict(common,scope="downstream",threads="32")
    base = dict(common,scope="component",threads="12")
    retry = dict(hits="13",recovery_significant_hits="7",genes="10")
    scalar = dict(n="7",supplement="abc",scalar_vs_original="0",scalar_vs_regrouped="0",
                  regrouped_vs_original="0",examples="[]")
    oracle = dict(duplicates="5",genes="10",bounds="1",ties="1",ranked="8")
    assert verify(cold,base,retry,scalar,oracle)["new"]==2
    for which,field in [(cold,"supplement"),(base,"primary"),(retry,"hits"),
                        (scalar,"regrouped_vs_original"),(oracle,"duplicates")]:
        value = which[field]
        which[field] = "6"
        with pytest.raises(ValueError):
            verify(cold,base,retry,scalar,oracle)
        which[field] = value
