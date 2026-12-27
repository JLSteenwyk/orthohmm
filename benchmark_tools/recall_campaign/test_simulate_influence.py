import numpy as np
import pytest
import simulate_influence as sim


def test_condition_not_global():
    x = dict(stage="dev",mode="seq",seed=11,condition="a",policy="p",added_tp=2,added_fp=0,
             d_precision=.0001,d_f1=.001,d_recall=.01)
    a,b,c = sim.strata([x,dict(x,condition="b",d_precision=-1e-10),
                        dict(x,condition="c",d_f1=-.006),dict(x,condition="c",seed=12,d_f1=.008)])
    assert a["passed"] and not b["passed"] and not c["passed"]
    with pytest.raises(ValueError):
        list(sim.strata([x,x]))


def test_no_activity():
    g = np.arange(3,dtype=np.int32)
    h = g,g,np.ones(3)
    actual = sim.infer("rank1.drop.primary.all","seq",g,g,g,g,h,h)
    np.testing.assert_array_equal(g,actual)
