import pytest
from factorial_summary import attribute


def test_attribution_additive_and_interaction_without_rounding():
    v={k:3+2*bool(k&1)-bool(k&8)+6*((k&6)==6) for k in range(16)}
    out=list(attribute(v))
    assert [r["average"] for r in out]==[2,3,3,-1]
    assert [r["first"] for r in out]==[2,0,0,-1]
    assert [r["last"] for r in out]==[2,6,6,-1]
    assert [r["positive"] for r in out]==[8,4,4,0]
    assert [r["negative"] for r in out]==[0,0,0,8]
    assert all(r["change"]==7 for r in out)
    v.pop(3)
    with pytest.raises(ValueError):
        list(attribute(v))
