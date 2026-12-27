import pytest
import group_readback as g


def test_conflict_is_not_assigned_to_every_method():
    # QfO tree rates use two successes and two failures as pseudocounts.
    axis = round(8/12,8)
    z = dict(configuration="method",arm="external",endpoint="TreeFam-A",precision=axis,recall=axis,f1=axis,tp=6,fp=2,fn=2)
    u = {("one",):dict(positive=8,cross=8,forced_negative=3)}
    r = dict(unit="one",tp=6,fp=2,fn=2,forced_fp=2,already_called_fp=2,omitted_positive=0,omitted_negative=0,
             cross_tp_signature="9"*64,closure_signature="a"*64)
    assert not g.summarize(z,[r],u)["disjoint_excluded"]
    with pytest.raises(ValueError):
        g.summarize(dict(z,precision=.75),[r],u)
    r.update(already_called_fp=1,omitted_negative=1)
    assert g.summarize(z,[r],u)["units_violating"]==1
    with pytest.raises(ValueError):
        g.summarize(dict(z,configuration="OrthoHMM2-Seq"),[r],u)
    with pytest.raises(ValueError):
        g.summarize(z,[dict(r,forced_fp=1)],u)
