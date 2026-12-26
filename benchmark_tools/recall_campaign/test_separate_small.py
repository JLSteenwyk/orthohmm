import pytest
from separate_small import parity,ARMS


def test_complete_bound_to_parent():
    r = dict(stage="dev",seed=1,condition="turnover",joins=1,crossing=2,protected=1,excluded=0,
             control_tp=4,control_fp=3,control_fn=1,tp=5,fp=3,fn=0,added=1)
    ref = [dict(**r,endpoint="native")]
    scores = [dict(**r,experiment=k) for k in ARMS]
    assert parity(scores,ref)
    for bad in (scores[:-1],scores+[scores[-1]],scores[:-1]+[dict(scores[-1],tp=4)]):
        with pytest.raises(ValueError):
            parity(bad,ref)
