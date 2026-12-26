import numpy as np
import pytest
from signed_transfer import evaluate,pairs,trial


def test_closure_sparse_vs_dense():
    rng = np.random.default_rng(42)
    for n in (1,5,155):
        sp = rng.integers(0,6,n)
        for k in (1,13,55):
            g = rng.integers(0,k,n)
            assert np.array_equal(pairs(g,sp),trial.closure(g,sp))


def test_disjoint_gain_and_loss():
    names = list("abcdef")
    sp = np.arange(6)
    ctrl = np.array([0,0,0,0,1,2])
    merged = np.array([0,0,0,0,1,1])
    final = np.array([0,0,4,4,1,1])
    target = np.array([1,15,29])
    truth = dict(ortholog_pairs=[("a","b"),("c","d"),("e","f")])
    prep = ("prior",truth,None,names,None)
    ctl = trial.summary(pairs(ctrl,sp),target)
    stats = dict(extra=1,joins=1,splits=1,projection="unused")
    data = names,sp,(ctrl,merged,final),stats
    a,b = evaluate(data,prep,ctl)
    assert a["added_tp"]==b["added_tp"]==1
    assert a["removed_fp"]==0 and b["removed_fp"]==4 and b["f1"]==1
    with pytest.raises(ValueError):
        list(evaluate(data,prep,dict(ctl,tp=0)))
    final[-1]=2
    with pytest.raises(ValueError):
        list(evaluate(data,prep,ctl))
