import numpy as np
import pytest

from copy_mosaic import diagnose,choices,project,trial


def test_neighbors_and_component_veto():
    # One union of two origins. External families 3 and 4 cover opposite taxa.
    sp = np.array([2,70,0,2,70],np.int32)
    primary = np.array([0,1,1,3,4])
    g = np.array([0,0,0,3,4])
    keys = np.array([1,2],np.int64)
    q,t = np.array([3,2]),np.array([0,4])
    h = trial.rec.evidence.Leaders(np.array([0,1,1,1,1,1]),np.array([3]),np.ones(1),np.zeros(1))
    data,_ = diagnose(sp,primary,g,keys,h,(q,t))
    assert list(data["H"])==[1,1]
    assert list(data["U"])==[3,1]
    rules = {tag:(sel,drop) for tag,sel,drop in choices(g,keys,np.zeros(5,bool),data)}
    active,drop = rules["U_complement_half"]
    assert list(drop)==[1,2] and not len(rules["D_all_full"][1])
    new = project(primary,g,active)
    assert new[0]!=new[1] and new[1]==new[2]
    assert new[3]==3 and new[4]==4
    g[4] = 3
    assert list(diagnose(sp,primary,g,keys,h,(q,t))[0]["U"])==[4,1]
    with pytest.raises(ValueError,match="disjoint"):
        diagnose(sp,primary,g,np.array([7]),h,(q,t))
