from itertools import product

import numpy as np
import pytest

import representation_summary as study


def test_condition_means_are_paired_within_complete_histories():
    values = np.array([[[0.,1.,0.],[1.,0.,.5]],
                       [[0.,0.,1.],[1.,1.,.5]],
                       [[np.nan,np.nan,np.nan],[.2,.7,.8]]])
    draws = np.array([[0,0,2],[1,2,1],[2,2,2],[0,1,2]])
    score = study.summarize(values,draws)
    assert score["histories"]==2 and score["dF"]==.5
    assert score["dP_low"]==score["dP_high"]==.5
    assert score["dF_low"]<.5<score["dF_high"]
    values[0] = np.nan
    assert study.summarize(values,draws)["dP_low"] is None


def test_compare_change_in_treatment_not_just_change_in_recovery():
    cases = {f"{c}_{seed}":dict(seed=str(seed),condition=c)
             for c,seed in product(("A","B"),(1,2))}
    scores = {}
    for case,kind,arm in product(cases,("matched","genes"),study.ARMS):
        offset = .02 if kind=="genes" else 0
        extra = (.10 if kind=="matched" else .08) if arm=="recovery" else 0
        scores[case,kind,"seq",arm] = {k:.5+offset+extra for k in study.M}
    rows = [v for v in study.for_panel("p",cases,scores,417)
            if v["kind"]=="genes" and v["condition"]=="all" and v["mode"]=="seq"]
    outcome,change = rows
    assert outcome["dF"]==pytest.approx(.08)
    assert change["dF"]==pytest.approx(-.02)
    assert change["P_decreases"]==change["F_warnings"]==4


def test_successful_counts_must_reconcile_even_when_metrics_do_not_change():
    current = dict(mode="seq",case="X",tp="3",fp="1",fn="1",predicted_pairs="4",
                   precision=".75",recall=".75",f1=".75",coverage="1",calls="a")
    study.one_score(current,4)
    with pytest.raises(ValueError,match="truth"):
        study.one_score(current,5)
    delta = dict.fromkeys((*study.DIFFS,*study.DELTA,*study.PARTS),"0")
    delta.update(changed_bytes="1",calls="1",lost_tp="1",added_tp="1")
    delta.update({k:"NA" for k in study.PARTS[2:-2]})
    updated = dict(current,calls="b")
    study.pairing(current,updated,delta)
    with pytest.raises(ValueError,match="digest"):
        study.pairing(current,current,delta)
    with pytest.raises(ValueError,match="balance"):
        study.pairing(current,updated,dict(delta,added_fp="1"))
