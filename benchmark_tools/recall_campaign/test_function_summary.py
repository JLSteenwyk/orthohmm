import pytest

from function_summary import coverage, overlap


def scored(**kwargs):
    return dict(dict(metric="GO", pairs=10, population=4, scored=4, shared=2, changed=0, shared_sum=1.,
                     phy_shared_sum=1., unshared_sum=.5, raw_mean=.375, score=.3750001), **kwargs)


def test_different_denominators():
    row = coverage([dict(proteins=4,covered=2),dict(proteins=1,covered=1)])
    assert row["coverage"]==.6 and row["median"]==.75
    with pytest.raises(ValueError):
        coverage([dict(proteins=3,covered=4)])
    v = overlap(scored(),scored(scored=2,population=2,unshared_sum=0,raw_mean=.5,score=.5))
    assert v["other_n"]==2 and v["other_mean"]==.25 and v["phy_other_mean"] is None
    assert v["mix"]==v["raw_minus_phy"]==-.125 and not v["shared_gap"]


def test_fas_disjoint():
    v = scored(metric="FAS",population=10,score=.375,shared=0,shared_sum=0,phy_shared_sum=0,unshared_sum=1.5)
    assert overlap(v,v)["common_mean"] is None
    with pytest.raises(ValueError):
        overlap(dict(v,score=.3750001),v)
    with pytest.raises(ValueError):
        overlap(dict(v,population=4),v)


def test_zero_remainder_only_tolerates_reordered_float_summation():
    v = scored(scored=2,population=2,unshared_sum=2.22e-16,raw_mean=.5,score=.5)
    assert overlap(v,v)["mix"]==0
    with pytest.raises(ValueError):
        overlap(dict(v,unshared_sum=1e-13),v)


@pytest.mark.parametrize("bad",[dict(changed=1),dict(shared=5),dict(population=10),dict(unshared_sum=1.),
                              dict(phy_shared_sum=.999),dict(score=.3750006)])
def test_corruption(bad):
    with pytest.raises(ValueError):
        overlap(scored(**bad),scored())
