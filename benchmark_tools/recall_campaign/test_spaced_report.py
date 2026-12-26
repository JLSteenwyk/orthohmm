from spaced_report import branch
import pytest


def test_declines_are_not_removed_when_tp_increases():
    d=dict(d_f1=.003,precision=.9,recall=.9,f1=.9,d_recall=.01)
    a=dict(**d,d_precision=-.03,additions=2,d_tp=1,d_fp=1)
    b=dict(**d,d_precision=.01,additions=1,d_tp=1,d_fp=0)
    x=branch([a,b])
    assert x["marginal"]==2/3 and x["lower_precision"]==1 and x["d_precision"]<0
    with pytest.raises(ValueError):
        branch([{**b,"additions":0}])
