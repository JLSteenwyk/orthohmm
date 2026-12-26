import numpy as np
import pytest

from seq_transfer import compare,strata


def test_control_and_new_vetoes_not_conflated():
    truth = np.array([1,4,6])
    base = np.array([1,2,3])
    trial = np.arange(1,7)
    veto = np.array([1,2,4,5])
    results = {r["policy"]:r for r in compare(truth,base,trial,veto,np.zeros((4,3)))}
    r = results["alternative"]
    assert (r["added_tp"],r["lost_tp"],r["veto_tp"])==(1,1,2)
    assert (r["added_fp"],r["removed_fp"],r["veto_fp"])==(0,1,2)
    assert results["guard:0.00"]["added_tp"]==2
    with pytest.raises(ValueError):
        list(compare(truth,base,trial[1:],veto,np.zeros((4,3))))


def test_a_bad_realization_rejects_the_condition():
    data = dict(stage="dev",condition="A",policy="a",d_precision=0.,d_recall=.1,
                lost_tp=2,removed_fp=0,added_tp=3,added_fp=0,veto_tp=2,veto_fp=0)
    a,b = dict(**data,seed=1,d_f1=-.006),dict(**data,seed=2,d_f1=.025)
    assert not list(strata([a,b]))[0]["eligible"]
    with pytest.raises(ValueError):
        list(strata([a,a]))
