import pytest
from separate_summary import combine


def test_negative_condition_not_compensated_by_other():
    a = dict(experiment="A",seed=1,stage="dev",condition="x",added=1,
             d_tp=1,d_fp=0,precision=1,recall=1,f1=1,d_precision=.01,d_recall=.02,d_f1=.01)
    b = dict(a,condition="y",d_precision=-.001,d_fp=1,d_tp=0)
    screen = [dict(experiment="A",advance="True")]
    intervals,keep = combine([a,b],screen)
    assert not keep[0]["advance"] and keep[0]["mean_d_precision"]>0 and len(intervals)==6
    assert combine([a],screen)[1][0]["advance"]
    with pytest.raises(ValueError):
        combine([a,a],screen)
