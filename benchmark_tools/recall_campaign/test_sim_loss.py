import numpy as np
import pytest

from sim_loss_report import CODES,aggregate,result,validate
from sim_loss_trace import account,patterns


def toy():
    bits = np.arange(8,dtype=np.uint8)
    ev = dict(expanded=bits==0,co_seed=bits==0,connected=bits<=1,significant=bits==2,
              would_pass=(bits==2)|(bits==3),selected=(bits==2)|(bits==4))
    return bits,ev


def test_opportunities_disjoint():
    bits,ev = toy()
    observed = patterns(*[(bits&k)>0 for k in (4,2,1)])
    assert np.array_equal(bits,observed)
    data = list(account({},"phy",ev,observed,dict.fromkeys(CODES,1)))
    assert [next(k for k,v in r.items() if v and k.startswith("last_")) for r in data]==[
        "last_co_candidate","last_split_after_component","last_direct_hit_disconnected",
        "last_outside_filter_significant_if_scored","last_selected_not_significant",
        "last_weak_and_filtered","last_weak_and_filtered","last_weak_and_filtered"]
    ev["would_pass"][2] = False
    with pytest.raises(ValueError,match="Incompatible"):
        list(account({},"seq",ev,bits,dict.fromkeys(CODES,1)))


def test_all_histories():
    results = result()
    index = {(r["panel"],r["mode"],r["condition"],r["group"]):r for r in results}
    assert len(index)==176
    for (phase,mode,c,g),r in index.items():
        if g!="recovery_missed":
            continue
        a,b = [index[phase,mode,c,j] for j in ("peer_only_vs_recovery","both_missed")]
        assert r["count"]==a["count"]+b["count"]
        assert r["count"]==sum(r[k] for k in ("neither_direction_significant",
                                               "unobserved_passing_direction","significant"))
        assert r["count"]-index[phase,mode,c,"lost"]["count"]==(
            index[phase,mode,c,"control_missed"]["count"]-index[phase,mode,c,"gained"]["count"])
    r = index["final","phy","all","truth"]
    with pytest.raises(ValueError,match="partition"):
        validate(dict(r,eligible=-1),r["count"])
    with pytest.raises(ValueError,match="margins"):
        validate(dict(r,selected=0),r["count"])
    with pytest.raises(ValueError,match="totals"):
        list(aggregate({},dict(panel="final",mode="phy",condition="all",seeds=10,conditions=7)))
