import pytest

import influence_errors as ie


def test_overlap():
    data = dict(control=[0,0,1,2],wide=[1,1,1,1],cheap=[0,0,0,1],rank1=[1,1,2,2])
    scores = {k:dict(d_tp=t,d_fp=f) for k,t,f in (("wide",1,4),("cheap",1,1),("rank1",0,1))}
    joins,paired = ie.contrast(data,[0,0,1,2],[0,0,0,1],{(0,2)},scores)
    rec = {r["method"]:r for r in joins}
    assert rec["wide"]["between"]==3 and rec["wide"]["within"]==1
    assert rec["cheap"]["repeated"]==1 and rec["rank1"]["origins"]==2
    assert [r["both_fp"] for r in paired]==[0,1,1]
    assert [r["both_tp"] for r in paired]==[0,1,0]
    scores["cheap"]["d_tp"]=2
    with pytest.raises(ValueError):
        ie.contrast(data,[0,0,1,2],[0,0,0,1],{(0,2)},scores)


def test_invalid():
    for a,b,sp in (([0,0],[0,1],[0,1]),([0,1],[1,1],[1,1])):
        with pytest.raises(ValueError):
            list(ie.parts(a,b,sp,[1,1],set()))
