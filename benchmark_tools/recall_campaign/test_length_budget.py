from itertools import product

import pytest

import portable_audit
from length_budget import parse,subset,subgroups,additions


def item(**kwargs):
    return parse(dict(dict(index=0,scope="connected",within=0,short=1,unequal=1,indirect=1,
                           both=1,oh_only=2,of_only=3,neither=4),**kwargs))


def test_no_double_count_or_ineligible_additions():
    for a,b,c in product((0,1),repeat=3):
        q = item(short=a,unequal=b,indirect=c)
        g = subgroups(q)
        assert len(set(g))==len(g)
        assert ("either_length" in g)==bool(a or b)
        assert ("either_or_indirect" in g)!=("remaining" in g)
        assert not subgroups(dict(q,within=1))
    z = subset([item(),item(scope="control_hit")])
    assert (z["control"],z["recovery"],z["peer"],z["missed"])==(10,6,8,14)
    base = [dict(tp=3),dict(tp=3)]
    group = [item(),item(index=1,neither=0)]
    assert [v["add"] for v in additions(group,"all_missed",base)]==[7,3]
    assert [v["add"] for v in additions(group,"peer_only",base)]==[3,3]
    assert "add" not in base[0]


@pytest.mark.parametrize("case",[dict(scope="bad"),dict(within=2),dict(index=-1),dict(of_only=-2)])
def test_invalid_cube(case):
    with pytest.raises(ValueError):
        item(**case)


@pytest.mark.parametrize("file,key", [("R737_tips","flagged"),("R739_lengths","genes"),
                                      ("R304_intervals","complete"),("R310_space","eligible")])
def test_length_populations(monkeypatch,file,key):
    original = portable_audit.validation_register.records

    def reader(name,**kwargs):
        data = original(name,**kwargs)
        if name==file:
            data[0][key]="-1"
        return data

    portable_audit.lengths()
    monkeypatch.setattr(portable_audit.validation_register,"records",reader)
    with pytest.raises(ValueError):
        portable_audit.lengths()
