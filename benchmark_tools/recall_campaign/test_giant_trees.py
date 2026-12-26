import numpy as np
import pytest

from giant_trees import ARM, ENDPOINTS, permitted, schedule


def test_global_bound():
    rows = [dict(endpoint=name,arm=ARM,raw_support="False",max_gain=".00199") for name in ENDPOINTS]
    assert not permitted(rows)
    rows[0]["max_gain"]=".003"
    assert permitted(rows)
    with pytest.raises(ValueError):
        permitted(rows+rows[:1])
    with pytest.raises(ValueError):
        permitted(rows[:-1])
    rows[1]["max_gain"]="nan"
    with pytest.raises(ValueError):
        permitted(rows)


def test_independent_schedule():
    state = dict(block=np.array([1,1,1,0,0,2,2,2,2]),size=np.array([2,3,4]),
                 regime=np.array([0,1,1]),pilot=np.array([0,1,0],bool))
    assert schedule(state,"pilot")==([1],[((0,1,2),["global"])])
    assert schedule(state,"rest")==([2],[((5,6,7,8),["global"])])
    state["pilot"][2] = True
    assert schedule(state,"rest")==([],[])
    state["regime"][0] = 1
    with pytest.raises(ValueError):
        schedule(state,"rest")
