import numpy as np
import pytest
from guide_transfer import choice,distances,guide


def test_no_choice_on_incomplete_or_inaccurate_panel():
    records = [dict(case=i,method=m,status="failed" if i<35 else "complete",topology_gate="True")
               for i in range(40) for m in ("observed","sparse")]
    assert choice(records)=="observed"
    records[0]["topology_gate"] = "False"
    assert choice(records)=="sparse"
    records[5]["topology_gate"] = "False"
    assert choice(records) is None
    with pytest.raises(ValueError):
        choice(records[:-1])


def test_transfer_metric_identical_to_r348():
    sp = np.repeat(np.arange(4),4)
    a = np.random.default_rng(18).integers(0,28,(16,16))
    np.fill_diagonal(a,29)
    diag = a.diagonal().astype(float)
    v = guide.affinities(a,sp,diag)
    ctl, = (m for k,n,t,m in guide.distances(dict(observed=v,sparse=v,control=0*v),sp)
            if (k,n,t)==("observed","query","linear"))
    np.testing.assert_array_equal(ctl,distances(a,sp,diag))
