import pytest

from simulation_report import checked_groups, paired, summarize


def test_group_breaks_are_not_duplication_event_counts(tmp_path):
    f=tmp_path/"groups"
    f.write_text("x y\nz\n")
    r=checked_groups(f,[["x","z"],["y"]],list("xyz"))
    assert (r["fragmented"],r["merged"],r["singletons"])==(1,1,1)
    f.write_text("x y\ny z\n")
    with pytest.raises(ValueError):
        checked_groups(f,[["x","z"],["y"]],list("xyz"))


def test_pairs_and_failures_keep_different_denominators():
    p={("x","y"),("x","z")}
    q={("x","y"),("y","z")}
    meta=dict(precision=.5,recall=.5,f1=.5,coverage=1,fragmented=1,merged=1,singletons=1,
              groups=2,tp=1,fp=1,fn=1,status="complete",truth_sha256="1")
    a=("turnover",1,"phy")
    b=("turnover",2,"phy")
    lhs={a:(meta,p,q),b:(meta,p,q)}
    rhs={a:(dict(meta,precision=1,recall=1,f1=1,tp=2,fp=0,fn=0),q,q),
         b:(dict(meta,status="no_connected_markers",f1=None),None,q)}
    result=list(paired(lhs,rhs))
    contrast,=summarize(result)
    assert contrast["added_tp"]==contrast["removed_fp"]==1
    assert contrast["added_fp"]==contrast["removed_tp"]==0
    assert contrast["paired"]==contrast["candidate_failures"]==1
    assert contrast["d_f1"]==.5 and contrast["failure_zero_d_f1"]==0
    assert contrast["lo_f1"] is None and contrast["hi_f1"] is None
    with pytest.raises(ValueError):
        list(paired(lhs,{a:rhs[a]}))
    with pytest.raises(ValueError):
        list(paired(lhs,{a:(meta,q,p),b:rhs[b]}))


def test_failed_cases_are_not_fabricated_zero_scores():
    failure=dict(condition="divergent",seed=1,mode="phy",control="no_connected_markers",
                 candidate="no_connected_markers",failure_zero_d_f1=0)
    contrast,=summarize([failure])
    assert contrast["paired"]==0 and "d_f1" not in contrast
    assert contrast["control_failures"]==contrast["candidate_failures"]==1
