import pytest
from quartet_review import decision,summary


def test_unchanged_policy_does_not_advance():
    row=dict(experiment="veto",point_gate="True",advance="True",d_mean=".002")
    sample=dict(additions=1,withdrawals=0,added_tp=1,lost_tp=0,d_tp=1,d_fp=0,
                d_precision=0,d_recall=.001,d_f1=.0005,cross_roots=1)
    data=[dict(stage=s,condition=i,**sample,parent_edits=int(s=="dev"))
          for s in ("dev","validation") for i in range(7)]
    assert not decision(row,data)["advance"]
    data[-1]["parent_edits"]=1
    assert decision(row,data)["advance"]
    data[-1]["d_precision"]=-1e-10
    assert not decision(row,data)["advance"]
    with pytest.raises(ValueError,match="churn"):
        summary([dict(sample,d_fp=1)])
