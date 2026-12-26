import numpy as np
import pytest

from marker_contrast import evaluate


def test_count_abstentions():
    row = dict(case="a",seed=1,strict="no_eligible_markers",conclusion="abstain",eligible=False)
    rng = np.random.default_rng(12)
    assert evaluate([row],{},rng)[0]["result"]=="unknown"
    other = dict(row,case="b",seed=2,conclusion="rescue",eligible=True,d_precision=-.001,
                 d_recall=.1,d_f1=.03,split_recall=.9,clade_recall=.8,topology_gate=True)
    arms = {(r["case"],"sequence"):dict(precision=.9,recall=.9,f1=.9) for r in (row,other)}
    metrics,_ = evaluate([row,other],arms,rng)
    assert metrics["result"]=="fail" and metrics["coverage_after"]==.5
    assert metrics["lower_d_f1"]==pytest.approx(-.435)
    assert metrics["upper_d_f1"]==pytest.approx(.065)
    with pytest.raises(ValueError):
        evaluate([row,row],arms,rng)
    other["d_precision"] = 0
    assert evaluate([row,other],arms,rng)[0]["result"]=="conditional_pass"
    other["topology_gate"] = False
    assert evaluate([row,other],arms,rng)[0]["result"]=="fail"
