import numpy as np
import pytest
from calibration_fit import STRATA,choose,counts,training,pack,score,HistGradientBoostingClassifier


def test_exclude_one_bad_stratum_and_small_selection():
    g = [dict(weight="pairs",cut=.995,taxa=n,condition=c,tp=199,fp=1) for n,c in STRATA]
    assert choose(g)==dict(weight="pairs",cut=.995,tp=796,fp=4)
    for bad in (dict(tp=198),dict(tp=49,fp=0)):
        assert choose([*g[:-1],{**g[-1],**bad}]) is None
    with pytest.raises(ValueError):
        choose(g[1:])
    assert counts(np.array([True]),np.array([.2]),.9)["precision"] is None


def test_no_rate_leakage_or_shift_from_numeric_export():
    data = np.random.default_rng(123).normal(size=(150,5)).astype(np.float32)
    y = data[:,2]>0
    z = (16,1,"a",111,data,y,np.repeat([0,1],[10,140]))
    with pytest.raises(ValueError):
        training([z,(16,4,"b",*z[3:])])
    x,y,w,_ = training([z])
    assert np.isclose(w[:10].sum(),w[10:].sum())
    model = HistGradientBoostingClassifier(max_iter=5,max_leaf_nodes=4,random_state=7).fit(x,y)
    packed = pack(model)
    assert np.allclose(score(x,packed),model.predict_proba(x)[:,1],atol=1e-14,rtol=0)
    with pytest.raises(ValueError):
        score(np.array([[np.nan]*5]),packed)
