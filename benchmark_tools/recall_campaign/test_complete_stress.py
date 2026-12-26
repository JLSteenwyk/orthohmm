import pytest
from complete_stress import summarize,CANDIDATE


def test_paired_support_and_transfer_guard():
    data = [dict(seed=seed,condition=c,experiment=tag,precision=.9,recall=.7,f1=.8,
                 d_precision=.01,d_recall=0,d_f1=.01,joins=1,splits=int(tag==CANDIDATE),
                 added_tp=1,added_fp=1,removed_fp=1,lost_tp=1)
            for c in ("turnover","divergent_turnover")
            for tag in ("bridge",CANDIDATE) for seed in range(10)]
    assert all(r["protected"] for r in summarize(data))
    data[-1]["d_recall"] = -1e-6
    assert not summarize(data)[-1]["protected"]
    data[-1]["seed"] = 8
    with pytest.raises(ValueError):
        summarize(data)
