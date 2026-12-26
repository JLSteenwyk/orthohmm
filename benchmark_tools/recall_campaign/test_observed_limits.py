from copy import deepcopy

import pytest
from tradeoffs import screen_key,ENDPOINTS,point
from observed_limits import summary,classify
from panel import aggregate


def test_single_mode_never_assumed_phy():
    trial = {"experiment":"same"}
    assert screen_key(trial,{"seq"})==("seq","same")
    with pytest.raises(ValueError):
        screen_key(trial,{"seq","phy"})
    assert screen_key({**trial,"mode":"phy"},{"phy","seq"})==("phy","same")


def example(label,index):
    value = {e:(.7,.7,.7) for e in ENDPOINTS}
    panel = {k:deepcopy(value) for k in ("OrthoHMM2-Phy","OrthoHMM2-Seq","OrthoFinder-Phy")}
    controls = dict(canonical=panel,selected=panel,historical=panel)
    value[ENDPOINTS[index]] = (1.,1.,1.)
    t = point("full","test","phy",label,value,controls)
    t = classify(t,controls,value)
    for e in ENDPOINTS:
        t["ref_f_"+e] = .7
    check = aggregate({**panel,"OrthoHMM2-Phy":value})["OrthoHMM2-Phy"]
    assert t["mean_rank"]==check["mean_rank"]
    assert t["primary_joint"]==check["primary_joint_frontier"]
    return t


def test_crossed_objectives_not_a_joint_method():
    entries = [example(str(i),i) for i in range(5)]
    info,stats = summary("full","phy","any",entries*2)
    assert info["vectors"]==5 and info["rows"]==10
    assert info["max_mean_f1"]==pytest.approx(.76)
    assert info["theoretical_envelope"]==1.
    assert info["reached_mean"]==0 and info["reached_all_five"]==0
    assert all(r["at_goal"]==2 for r in stats)
    assert summary("full","seq","none",[])[1]==[]
