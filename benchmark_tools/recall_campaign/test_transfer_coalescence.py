import numpy as np
import pytest

import transfer_coalescence as tc


def test_counting():
    a = np.array([0,1,2,3])
    b = np.zeros_like(a)
    c = np.array([0,0,1,1])
    truth = {(0,1),(1,2)}
    record = dict(tp=0,fp=0,fn=2,precision=0,recall=0,f1=0)
    out = tc.evaluate(a,b,c,a,truth,record)
    assert out["cheap"]["d_tp"]==2 and out["guard"]["d_tp"]==1
    assert out["cheap"]["d_fp"]==4 and out["guard"]["d_fp"]==1
    with pytest.raises(ValueError):
        tc.evaluate(a,c,b,a,truth,record)


def test_gates():
    records = [dict(taxa=n,policy="guard",seed=i,d_tp=1,d_fp=0) for i in (1,2) for n in (24,40)]
    stats = [dict(taxa=n,policy="guard",condition=c,passed=True)
             for n in (24,40) for c in ("turnover","divergent_turnover")]
    assert tc.verdict(records,stats)["advance"]
    assert not tc.verdict(records[:-1],stats)["advance"]
    stats[0]["passed"] = False
    assert not tc.verdict(records,stats)["advance"]
    with pytest.raises(ValueError):
        tc.verdict(records,stats[:-1])
