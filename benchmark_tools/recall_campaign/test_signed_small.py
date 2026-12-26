from signed_small import evaluate
import pytest


def test_no_credit_for_inactive_splits_or_averaging_losses():
    data = []
    for stage,n in [("dev",10),("validation",5)]:
        for i in range(7):
            for j in range(n):
                for tag in ("valid","inactive","fail"):
                    data.append(dict(stage=stage,condition=i,seed=j,experiment=tag,
                        splits=int(tag!="inactive"),d_precision=-.00001 if i==0 and tag=="fail" else .001,
                        d_recall=.02,d_f1=.011,split_tp=0,split_fp=0,split_f1=0.))
    roster = ["valid","inactive","fail"]
    conditions,results = evaluate(data,roster)
    assert len(conditions)==42 and [r["advance"] for r in results]==[True,False,False]
    assert results[2]["failed"]==2
    with pytest.raises(ValueError):
        evaluate(data+[data[0]],roster)
