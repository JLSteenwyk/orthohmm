import pytest

from repeat_alternate_summary import matched


def test_cost_crosswalk():
    a = [dict(sample=s,block=str(b),implementation=i,position="1",genes="14",primary="9",
              secondary="7",ranked="5",inputs=s,ranks="x") for s in ("qfo","ob4")
         for b in range(5) for i in ("old","new")]
    b = [dict(r,cpu_s="5.1") for r in reversed(a)]
    matched(a,b)
    with pytest.raises(ValueError,match="Different"):
        matched(a,b[:-1])
    for key in ("inputs","ranks","secondary","position"):
        with pytest.raises(ValueError,match="Changed"):
            matched(a,[*b[:-1],{**b[-1],key:"changed"}])
