import numpy as np
import pytest
import influence_review as ir


def test_independent_counts():
    x,y = np.array([0,1,1]),np.array([2,2,3])
    v = ir.metrics(np.array([0,0,0,1]),np.array([0,0,1,1]),x,y)
    assert v["tp"]==2 and v["fp"]==0 and v["fn"]==1
    assert v["f1"]==pytest.approx(.8)


def test_paired_conditions():
    rows = [dict(taxa=n,policy=p,seed=i,condition=x,d_tp=int(i<2),d_fp=0,
            d_precision=-.001 if p=="rank1" and x=="b" else 0.,
            d_f1=.01,d_recall=.02,tested=12,novel=1,cost=.1,projection_cpu=.01)
            for n in (24,40) for p in ir.study.CODES for i in range(10) for x in "ab"]
    out = {r["policy"]:r for r in ir.verdict(rows,list(ir.summarize(rows)))}
    assert out["cheap"]["advance"] and out["cheap"]["active24"]==2
    assert not out["rank1"]["advance"]
    with pytest.raises(ValueError):
        list(ir.summarize(rows[:-1]))
