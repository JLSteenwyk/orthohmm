import numpy as np
import sync_exposure as sx


def test_prediction_uses_original_votes_not_refinement():
    sp = np.arange(4,dtype=np.int32)
    # Only 0-1 qualify; 2 has an ambiguous choice and cannot be assigned.
    edges = np.array([(0,1,1.),(1,0,1.),(2,3,1.)])
    votes = sx.sr.sync.leaders(sp,(edges[:,0].astype(int),edges[:,1].astype(int),edges[:,2]))
    pred,cost = sx.predict(sp,sp,sp,votes)
    assert pred.tolist()==[0,0,2,3] and cost["offers"]==cost["admitted"]==1


def test_requires_both_exposed_subsets():
    rows = [dict(stage=s,passed="True",active=1) for s in ["dev","validation"] for _ in range(7)]
    assert sx.passed(rows) and not sx.passed(rows[:-1])
    rows[0]["passed"] = "False"
    assert not sx.passed(rows)
    rows[0]["passed"] = True
    for r in rows[7:]:
        r["active"] = 0
    assert not sx.passed(rows)
