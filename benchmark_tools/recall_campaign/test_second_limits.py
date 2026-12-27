import pytest
import second_limits as sl


def row(**overrides):
    d = dict(index=0,tp=16,fp=1,fn=9,divisor=1,slots=3,two_way=1,cover_pairs=2,cover_slots=1,
             all_eligible=8,existing=2,one_slot=3,all_open=4,all_members=4,plus_singletons=5,
             all_passing=6,endpoint="TreeFam-A")
    return sl.parse(dict(d,**overrides))


def test_opportunities_not_double_counted():
    cells = list(sl.bounds("TreeFam-A",[row()]))
    assert [c["tp_added"] for c in cells]==[0,3,4,4,5,6,2,5,6,6,7,8]
    assert cells[0]["delta_f1"]==0
    assert cells[-1]["precision"]==round(26/29,8)
    assert cells[-1]["recall"]==round(26/29,8)


@pytest.mark.parametrize("k,n",(("cover_pairs",1),("slots",2),("all_open",2),("existing",3),
                                ("two_way",5),("plus_singletons",3),("divisor",2),
                                ("fn",7),("all_passing",7),("slots",-1)))
def test_invalid(k,n):
    with pytest.raises(ValueError):
        row(**{k:n})
