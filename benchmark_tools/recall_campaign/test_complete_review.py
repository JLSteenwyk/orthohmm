import pytest
from complete_review import CONDITIONS,JOINT,SPLIT,panel,summary


def test_correct_denominator_and_loss_accounting():
    scores = [dict(experiment=method,seed=seed,condition=c,precision=.8,recall=.7,f1=.75,d_precision=0,
             d_recall=.02,d_f1=.01,joins=1,splits=s,tp=80,fp=20-s,d_tp=2,d_fp=1-s,added_tp=2,
             added_fp=1,removed_fp=s,lost_tp=0) for seed in panel.design(40)[1] for c in CONDITIONS
             for s,method in enumerate(("bridge",JOINT))]
    entries = summary(scores)
    assert sum(r["eligible"] for r in entries)==9
    for r in entries:
        assert r["seeds"]==10
        if r["experiment"]==SPLIT:
            assert r["added_tp"]==0 and r["removed_fp"]==r["cases"]
    scores[-1]["d_precision"] = -1e-6
    assert not any(r["eligible"] for r in summary(scores))
    scores[0]["added_tp"] = 1
    with pytest.raises(ValueError):
        summary(scores)
    with pytest.raises(ValueError):
        summary(scores[1:])
