"""Failure guards for archived paired simulations."""
import numpy as np
import pytest

from contrast_readback import calls,contrasts,score


def test_set_validation():
    assert calls([1],["b","a"],[2,1],[0,0])=={("a","b")}
    for keys,sp,g in (([1,1],[0,1],None),([2],[0,1],None),([1],[0,0],None),([1],[0,1],[0,1])):
        with pytest.raises(ValueError):
            calls(keys,["a","b"],sp,g)
    v = score({1,2},{2,3,4})
    assert (v["tp"],v["fp"],v["fn"],v["f1"])==(1,1,2,.4)


def test_standard_transfer_is_conditional():
    rng = np.random.default_rng(1)
    first = dict(seed=1,d_precision=0.,d_recall=0.,d_f1=0.,d_tp=0,d_fp=0)
    card,intervals = contrasts("dev","test",8,[first],rng)
    assert card["eligible"] and card["active"]==0 and card["complete"]==1
    assert len(intervals)==3 and all("lo" not in r for r in intervals)
    updated = dict(first,seed=2,d_precision=-1e-10,d_recall=.01,d_f1=.004,d_tp=3,d_fp=1)
    assert not contrasts("dev","test",8,[first,updated],rng)[0]["eligible"]
    with pytest.raises(ValueError):
        contrasts("dev","test",8,[first,first],rng)
