import pytest
from defer_stress import review,CONDITIONS


def test_gate_checks_each_condition_after_block_resampling():
    scores = [dict(taxa=t,seed=i,condition=c,joins=1,precision=.96,recall=.61,f1=.75,
                d_precision=0.,d_recall=.01,d_f1=.004,d_tp=27,d_fp=1)
              for t in (24,40) for i in range(10) for c in CONDITIONS]
    assert all(r["advance"] for r in review(scores))
    scores[-1]["d_precision"] = -.000001
    assert not any(r["advance"] for r in review(scores))
    scores[1]["seed"] = 2000
    with pytest.raises(ValueError,match="Unpaired"):
        review(scores)
