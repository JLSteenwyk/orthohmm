import numpy as np
import pytest

import anchor_intervals as ai
import anchor_changes as ac
import anchor_units as au
import journal_groups as j


def test_family_weights_match_complete_recalculation():
    refs = [({"a","b","c"},{"u"}),({"d","e"},set())]
    x = [{"a","b","x"},{"c"},{"u","d","e"}]
    y = [{"c","b","a","u"},{"x"},{"d","e"}]
    cells = [j.intersections(refs,groups,set())[1] for groups in (x,y)]
    data = [au.anchors(groups,refs,counts) for groups,counts in zip((x,y),cells)]
    sizes = {1:3,2:2}
    anchors = ac.parse(au.joint("model",refs,*data),sizes)
    for omit in (True,False):
        old,new,total,detail = ac.account(anchors,omit)
        matrix = [ai.family_matrix(sizes,c,omit) for c in cells]
        weights = ai.samples(2,30)
        records,joint = ai.summaries("model","check",matrix,weights)
        assert joint[0]["total"]==30 and joint[1]["total"]==2
        assert len(records)==4
        for r in records:
            k = r["metric"]
            assert r["control"]==pytest.approx(float(old[k]))
            assert r["recovery"]==pytest.approx(float(new[k]))
            assert r["change"]==pytest.approx(float(total[k]))
            assert r["positive"]+r["negative"]+r["tied"]==r["samples"]==30
            assert r["low"]<=r["high"]
            assert r["leave_min"]<=r["leave_max"]


def test_multiplicity_and_seed():
    raw = np.random.Generator(np.random.PCG64(7)).integers(5,size=(15,5))
    ref = np.array([np.bincount(row,minlength=5) for row in raw])
    w = ai.samples(5,15,seed=7)
    assert np.array_equal(w[6:],ref)
    assert np.array_equal(w[1:6],1-np.eye(5))
    assert np.all(w[0]==1)
    assert np.array_equal(w,ai.samples(5,15,seed=7))


def test_omit_empty_scores():
    m = ai.family_matrix({1:2,2:6},[],True)
    data = ai.scores(m,ai.samples(2,20))
    assert all(np.array_equal(v,np.zeros(23)) for v in data.values())


@pytest.mark.parametrize("field,value",[("size",0),("unit",2),("hit",0),("hit",3),("masked",1)])
def test_bad_intersection(field,value):
    row = dict(hit=1,unit=1,size=1,masked=0)
    row[field] = value
    with pytest.raises(ValueError):
        ai.family_matrix({1:2},[row],False)


def test_sign_and_ties():
    a = np.array([0.,-.005,.004,-.1,.8,.0000000000001])
    b = np.array([.5,.2,.6,0.,-.4,-.3])
    assert ai.signs(a)==dict(negative=2,positive=2,tied=2)
    assert ai.reversal(a,b)==dict(pair_up_gene_down=1,pair_down_gene_up=1)


def test_fails_if_precision_component_is_edited(monkeypatch):
    original = ai.records

    def changed(key,**kw):
        table = original(key,**kw)
        if key=="R1040_components":
            table[0]["via_true"]="0.125"
        return table

    monkeypatch.setattr(ai,"records",changed)
    with pytest.raises(ValueError,match="via_true"):
        ai.run()
