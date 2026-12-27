import numpy as np
import pytest

import path_effects as result
import path_quartets as routing


def test_frozen_points():
    assert routing.RULES==result.ORDER and routing.PRIMARY=="path"
    baseline = result.anchor("R138")[result.PHY]
    table = {k:baseline.copy() for k in result.ORDER}
    points = list(result.summary(baseline,table))
    assert all(r["delta_mean"]==0 and r["eligible"]==0 and r["no_loss"]==1 for r in points)
    for k in result.ORDER:
        for e,(p,_,_) in baseline.items():
            table[k][e]=(p,1,2*p/(1+p))
    points = list(result.summary(baseline,table))
    assert [r["rule"] for r in points if r["eligible"]]==["path"]
    p = np.nextafter(baseline["VGNC"][0],0)
    table["path"]["VGNC"]=(p,1,2*p/(1+p))
    points = list(result.summary(baseline,table))
    assert not any(r["eligible"] for r in points)


def test_two_half_incidences(monkeypatch):
    monkeypatch.setitem(result.SIZES,"Three Kingdoms",2)
    u = [dict(weight=1,old_tp=2,old_fp=1,old_fn=3,tp=3,fp=1.5,fn=2)]*2
    v = dict(direct_tp=1,direct_fp=.5,induced_tp=0,induced_fp=0)
    counts = dict(precision=2/3,recall=.6,f1=12/19,delta_precision=0,delta_recall=.2,
                  delta_f1=12/19-.5,verified_units=2,added_tp=2,added_fp=1,
                  direct_tp=2,direct_fp=1,direct_scored=3,direct_labelled=3,
                  induced_tp=0,induced_fp=0,induced_scored=0,induced_labelled=0,
                  induced_w_tp=0,induced_w_fp=0,direct_w_tp=2,direct_w_fp=1,
                  lost_tp=0,removed_fp=0,tp=6,fp=3,fn=4,marginal_precision=2/3)
    def go(v):
        return result.review("Three Kingdoms",u,[v,v],counts,counts,(2/3,.4,.5))
    assert go(v)[1]["added_precision"]==2/3
    with pytest.raises(ValueError,match="Unbalanced"):
        go(dict(v,direct_fp=1))


@pytest.mark.parametrize("ep",result.DRAW)
def test_same_bootstrap_samples(ep,monkeypatch):
    monkeypatch.setattr(result,"N",1010)
    old = np.array([[2,3,1],[3,1,4],[4,0,8]])
    w = np.ones(3)
    new = old.copy()
    new[0]+=np.array([1,0,-1])
    values = np.concatenate(list(result.paired(ep,w,old,[old,new,new])))
    assert values.shape==(1010,3,3)
    assert np.array_equal(values[:,0],np.zeros((1010,3)))
    assert np.array_equal(values[:,1],values[:,2])
    assert values[:,1].max()>0
    with pytest.raises(ValueError,match="No paired"):
        list(result.paired("VGNC",w,old,[new]))
