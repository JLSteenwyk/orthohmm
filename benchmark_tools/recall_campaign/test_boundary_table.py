import pytest

from boundary_table import LAYERS,oracle,result,unit


def item(t,e,f,w):
    return dict(tp=t,fp=e,fn=f,divisor=w,none=0,all_eligible=f)


def test_prior_then_mean_and_unequal_weights():
    x = [item(2,1,1,1),item(9,0,0,3)]
    p,r,_ = oracle("OrthoBench",x,"none")
    assert p==r==5/6
    p,r,_ = oracle("SwissTrees",x,"none")
    assert p==r==round((4/7+11/13)/2,8)
    with pytest.raises(ValueError,match="pooled"):
        oracle("SwissTrees",x,"none",outside=1)


def test_non_nested_masks():
    z = dict.fromkeys(LAYERS,0)
    z.update(item(1,2,3,1),endpoint="VGNC",membership=1)
    with pytest.raises(ValueError,match="opportunity"):
        unit(z)


def test_all_bounds():
    summary = result()
    assert len(summary)==80
    z = {r["endpoint"]:r for r in summary if r["layer"]=="closure" and r["assumption"]=="retain_f"}
    assert z["Three Kingdoms"]["minimum_outside_to_target"]==250
    assert z["TreeFam-A"]["minimum_outside_to_target"]==2054
    assert z["SwissTrees"]["minimum_outside_to_target"] is None
