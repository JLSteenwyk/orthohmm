import pytest
import path_challenge as task


def test_path_challenge_protects_each_condition_and_requires_complete_cases(monkeypatch):
    monkeypatch.setattr(task,"TESTS",2)
    monkeypatch.setattr(task,"COUNTS",dict(dev=7,validation=7))
    data = [dict(experiment=label,stage=stage,condition=c,seed=1,precision=.9,recall=.8,f1=.85,
            additions=1,d_tp=1,d_fp=0,d_precision=.01,d_recall=.01,d_f1=.01)
            for label in ("name:original","name:direct") for stage in task.COUNTS for c in range(7)]
    _,tested = task.summary(data)
    assert [r["advance"] for r in tested]==[True,True,False,False]
    data[-1]["d_precision"] = -1e-9
    assert not any(r["advance"] for r in task.summary(data)[1])
    with pytest.raises(ValueError):
        task.summary(data[:-1])
