import numpy as np
import pytest

from fragment_report import counts,paired,strata


def test_strata():
    x,y,z = ("a","b"),("b","c"),("c","d")
    parts = strata({x,y,z},{"c","d"})
    assert parts["neither"]=={x} and parts["one"]=={y}
    assert parts["both"]=={z} and parts["affected"]=={y,z}
    row = counts({y,z},{z},{x,y},{z},None)
    assert (row["tp"],row["fp"],row["fn"],row["direct_tp"])==(1,1,1,0)
    assert row["vs_clean_lost_tp"]==row["vs_clean_gained_tp"]==1
    assert "vs_control_lost_tp" not in row


def test_paired_support():
    result,individual = paired([[.5,1,None],[None,.25,0],[.2,None,.1]],[-1,1,0],{})
    assert result["complete"]==1 and result["mean"]==.5
    assert individual==[(.5,.5,.5),(None,-.75,.25),(None,-.2,.8)]
    assert result["lower"]==pytest.approx(-.15)
    values = [[.5,.25,.5,1],[.5,.25,.5,1]]
    r,_ = paired(values,[1,-1,-1,1],{2:np.array([[1,0],[0,0],[1,1]])})
    assert r["lower"]==r["upper"]==r["lo"]==r["hi"]==.75
    with pytest.raises(ValueError):
        paired([[.1,1.5]],[-1,1],{})
