import numpy as np
import pytest

import expansion_intervals as ci
from matched_frontiers import score


def data():
    cube = np.tile(np.array([[1,2.,3],[1,2,3],[3,1,3]])[:,None,:],(1,len(ci.LABELS),1))
    cube[2,1,1] = 2
    return cube,np.ones(3)


@pytest.mark.parametrize("ep",["SwissTrees","OrthoBench","Three Kingdoms","YGOB"])
def test_unique_profiles_retain_paired_weights(ep):
    full,w = data()
    if ep=="OrthoBench":
        w = np.array([.125,.125,.5])
    units = list(ci.contract(full,w))
    assert len(units)==2
    compact,weights,n = ci.expand(units)
    assert n.tolist()==[2,1]
    a = ci.measures(ep,compact,weights,n[None,:])
    b = score(ep if ep!="YGOB" else "Three Kingdoms",full,w,np.ones((1,3)))
    assert np.allclose(a,b)
    got = dict(ci.effects(dict(zip(ci.LABELS,a[0],strict=True))))
    assert np.allclose(got["expansion"],got["matched_family"]+got["matched_guide"]+
                       got["root_filter"]+got["satellite"])
    r = list(ci.intervals(ep,compact,weights,n,got,300))
    assert len(r)==48 and r==list(ci.intervals(ep,compact,weights,n,got,300))
    for row in r:
        assert row["low_adjusted"]<=row["low"]<=row["high"]<=row["high_adjusted"]


def test_singletons_kept_in_yeast_counts():
    raw,w = data()
    raw[-1,:,:] = [0,.5,0]
    profiles = list(ci.contract(raw,w))
    assert len(profiles)==2
    assert sum(v["freq"] for v in profiles if v["truth"]==0)==1
    with pytest.raises(ValueError):
        ci.expand(profiles+profiles[-1:])
    raw[-1,1,0] = 1
    with pytest.raises(ValueError):
        list(ci.contract(raw,w))


def test_bad_units_rejected():
    raw,w = data()
    for bad in (-1,.3,float("nan")):
        raw[1,0,1] = bad
        with pytest.raises(ValueError):
            list(ci.contract(raw,w))
