import numpy as np
import pytest
from rival_review import errors,gates


def test_errors_distinguish_duplicate_from_nonfamily():
    p = {(0,1),(1,2),(3,4)}
    g = np.arange(5)
    new = np.array([0,0,0,1,1])
    result = errors(p,{(0,1)},{(0,1),(1,2)},g,new)
    assert result["mixed"]==1 and result["paralogs"]==result["unrelated"]==1
    with pytest.raises(ValueError):
        errors(p,{(0,1)},set(),g,new)


def test_admission_is_based_on_condition_means_and_paired_denominator():
    arms = [dict(stage=str(j),condition=k,seed=i+10*j,status="complete")
            for j in range(2) for i in range(10) for k in ("turnover","divergent_turnover")]
    scores = [dict(**r,endpoint="native",precision=1,recall=1,f1=1,d_precision=0,
                   d_f1=0,d_recall=0,d_tp=1,d_fp=0) for r in arms]
    assert all(r["passed"] for r in gates(scores,arms))
    scores[0]["d_precision"] = -1e-11
    assert not list(gates(scores,arms))[0]["passed"]
    with pytest.raises(ValueError):
        list(gates(scores[:-1],arms))
