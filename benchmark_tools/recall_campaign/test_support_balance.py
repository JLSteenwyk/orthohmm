import pytest

import support_balance as sb


def test_support_does_not_double_count_repeated_directions():
    assert sb.support(1,1)=="primary"
    assert sb.support("0","2")=="supplement_only"
    assert sb.support(0,0)=="neither"
    for a,b in ((-1,0),(2,1),(1,2)):
        with pytest.raises(ValueError):
            sb.support(a,b)


def test_unlabelled_is_not_a_negative(monkeypatch):
    previous = dict(after="x",directions="0",predicted=6,tp=1,fp=1,unlabelled=4)
    monkeypatch.setattr(sb,"records",lambda *a,**k:[previous])
    data = {("x",0,2):dict(added=4,tp=1,fp=1,unlabelled=2),
            ("x",0,0):dict(added=2,tp=0,fp=0,unlabelled=2)}
    merged = list(sb.count_bins("VGNC",{tuple(map(str,k)):v for k,v in data.items()}))
    assert [r["ppv"] for r in merged]==[None,.5,None]
    previous["fp"] = 5
    with pytest.raises(ValueError,match="reconcile"):
        list(sb.count_bins("VGNC",{tuple(map(str,k)):v for k,v in data.items()}))
