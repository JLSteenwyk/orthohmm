import pytest
from track_review import gates,contrasts,cli,CONDITIONS,ENDPOINTS


def designed_cohort():
    return [dict(taxa=n,condition=c,seed=seed,status="complete")
            for n in cli.design.SIZES for j in cli.design.BLOCKS
            for seed in cli.design.design(n,j)[1] for c in CONDITIONS]


def test_gate_does_not_hide_partial_or_stratum_losses():
    attempts = designed_cohort()
    scores = [dict(**r,endpoint=ep,d_tp=1,d_fp=0,d_precision=.01,d_recall=.01,d_f1=.01,
                   precision=.99,recall=.9,f1=.94)
              for ep in ENDPOINTS for r in attempts]
    intervals = list(contrasts(scores,attempts))
    assert len(intervals)==36 and all(r["passed"] for r in gates(intervals,scores,attempts))
    intervals[0]["delta"] = -.00001
    assert not next(gates(intervals,scores,attempts))["passed"]
    with pytest.raises(ValueError):
        list(contrasts(scores[1:],attempts))
    with pytest.raises(ValueError):
        list(contrasts(scores,attempts[:-1]))
