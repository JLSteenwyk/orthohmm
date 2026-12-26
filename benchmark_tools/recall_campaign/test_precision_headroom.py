import pytest

from precision_headroom import first, iso_precision, headroom, pooled_value, budget
from panel import prf


def test_target_recall_and_integer_boundary():
    assert iso_precision(.5,.9) is None
    assert iso_precision(1,1) == 1
    assert iso_precision(.98,.95) == pytest.approx(.9217821782178218)
    assert first(4,lambda n:n>4) is None
    assert first(0,lambda n:n==0) == 0
    assert first(13,lambda n:n>=8) == 8


@pytest.mark.parametrize("fp", [0, 1, 2])
def test_integer_budget_agrees_with_enumeration(fp):
    q = dict(endpoint="VGNC", tp=10,fp=fp,fn=14,eligible_positives=23)
    p,r,f = prf(10/(10+fp),10/24)
    q.update(precision=p,recall=r,f1=f)
    for k in range(14):
        assert budget(q,k) == max(t for t in range(20) if (10+k)/(10+k+fp+t)>=p)
    h = headroom(q,7,.99)
    assert h["needed_for_first_fp"] == (None if fp==0 else 10//fp)
    assert h["required_tp_at_zero_new_fp"] is None
    with pytest.raises(ValueError):
        budget(q,14)


def test_do_not_pool_families():
    q = dict(tp=25, fp=2, fn=11, reference_labels=3)
    for endpoint in ("SwissTrees", "TreeFam-A", "OrthoBench"):
        with pytest.raises(ValueError):
            pooled_value(dict(q,endpoint=endpoint),0,0)
