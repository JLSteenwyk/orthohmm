from itertools import product
from types import SimpleNamespace

import numpy as np
import pytest

import ancestral_bridges as alg
import bridge_check as independent
import bridge_panel as panel
from scores import flatten


def exhaustive(ep, data, target):
    def extend(row, extra):
        t,f,m = row
        return t+extra,f,m-extra
    options = product(*(range(m+1) for _,_,m in data))
    return min((sum(z) for z in options if independent.rates(ep,[
        extend(row,n) for row,n in zip(data,z,strict=True)])[0]>=target),default=None)


@pytest.mark.parametrize("ep,data",[
    ("VGNC",[(5,1,6)]),("TreeFam-A",[(9,3,4)]),
    ("SwissTrees",[(1,0,4),(8,3,2),(4,1,1),(0,0,0)])])
def test_opportunity(ep,data):
    for target in np.linspace(.35,1,87):
        assert exhaustive(ep,data,target)==independent.cost(ep,data,target)


@pytest.mark.parametrize("ep",panel.QFO)
def test_unit_scores(ep):
    ref = SimpleNamespace(name=ep, macro=ep!="VGNC")
    data = [(10,1,5)]*(18 if ep=="SwissTrees" else 1)
    result = [(12,2,3) for _ in data]
    start = flatten(ref,np.array(data))
    end = flatten(ref,np.array(result))
    update = {k:v for k,v in zip(panel.RATES,end)}
    update.update({"delta_"+k:y-x for k,x,y in zip(panel.RATES,start,end)})
    assert independent.confirm(ep,data,result,update)["loss"]==1
    update["delta_precision"]+=1.e-11
    with pytest.raises(ValueError,match="effect"):
        independent.confirm(ep,data,result,update)


def test_bound_and_illegal_move():
    base = np.array([[10,1,3]])
    after = np.array([[11,4,2]])
    assert np.array_equal(panel.projections(base,after)[1][1],[[11,1,2]])
    for bad in ([[10,0,3]],[[11,1,3]],[[9,2,4]]):
        with pytest.raises(ValueError,match="additive"):
            panel.projections(base,np.array(bad))


def test_identical():
    held = panel.anchor("R138")[panel.PHY]
    assert alg.RULES==panel.ORDER
    series = [dict(rule=k,kind=kind,endpoint=ep,**dict(zip(panel.RATES,held[ep])))
              for k,kind,ep in product(panel.ORDER,("observed","perfect_additions"),panel.QFO)]
    result = list(panel.panel(series))
    assert all(r["no_loss"]==1 and r["effect"]==r["eligible"]==r["delta_mean"]==0 for r in result)
    lead, = (r for r in result if r["primary"])
    assert lead["mean_rank"]==5.0 and lead["rule"]==alg.PRIMARY
    with pytest.raises(ValueError, match="Incomplete"):
        list(panel.panel(series[1:]))
