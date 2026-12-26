from collections import defaultdict
import pytest
import numpy as np
from copy_witnesses import classify,describe,neighbors


def test_distinguish_wrong_copy_location():
    g = [0,1,1,2,3,4,5]
    sp = [0,1,1,0,2,2,3]
    orth = neighbors([(0,2),(1,3),(0,4),(1,5),(0,6),(1,6)])
    hits = neighbors([(0,2),(0,4),(1,5),(0,6)])
    a = classify(0,1,g,sp,orth,hits,defaultdict(set))
    assert a["same_within"]==a["same_outside"]==a["same_within_hit"]==1
    assert a["same_outside_hit"]==0
    assert a["both_tracks"] and a["both_hits"] and not a["both_calls"]
    assert a["other_outside"]==2 and a["common"] and not a["common_hit"]
    assert classify(1,0,g,sp,orth,hits,defaultdict(set))==a
    with pytest.raises(ValueError):
        classify(1,2,g,sp,orth,hits,defaultdict(set))


def test_join_level_accounting_does_not_call_all_pairs():
    g = [0,1,1,0]
    out = list(describe(g,[0]*4,[0,1,1,0],{(0,1),(2,3)},set(),{(0,1),(1,3)},
                        np.array([3]),np.array([1])))
    assert all(r["wrong"]==1 and r["n"]==1 and r["called"]==2 and r["possible"]==4 for r in out)
    bad, = (v for v in out if not v["correct"] and v["witness"]=="same_within_hit")
    assert bad["one"]==1 and bad["two"]==0
