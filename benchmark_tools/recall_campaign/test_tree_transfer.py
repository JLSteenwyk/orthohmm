import numpy as np
import pytest
import tree_transfer as t
from reference import Reference


def test_batch_reader_requires_identical_engine_and_control(monkeypatch):
    code=t.digest(t.cross.__file__)
    receipts={"ob":dict(method=code,guide="of"),"qfo":dict(method=code,guide="of")}
    monkeypatch.setattr(t,"checked",lambda ds,run,path:(ds,receipts[ds],run))
    assert t.cross_record("qfo","R515b")[2]=="R515b"
    receipts["ob"]["guide"]="oh"
    with pytest.raises(ValueError):
        t.cross_record("qfo","R515b")
    receipts["qfo"]["method"]="different"
    with pytest.raises(ValueError):
        t.cross_record("qfo","R515b")


def test_source_coverage_and_protected_roots():
    groups=np.array([0,0,2,2,2,5])
    mcl=np.array([1,1,1,1,1,0])
    assert np.array_equal(t.canonical(mcl),[0,0,0,0,0,5])
    assert np.array_equal(t.inside(np.array([1,2,8,15]),groups,mcl),[1,15])
    for keys in ([5],[0],[1,1],[2,1],[-1],[36]):
        with pytest.raises(ValueError):
            t.inside(np.array(keys),groups,mcl)
    with pytest.raises(ValueError):
        t.canonical(np.array([0,1,-1]))


def test_changes_include_unchanged_group_minimum():
    a={"groups":np.array([0,0,0,3,4])}
    b={"groups":np.array([0,0,2,3,4])}
    for mode in ("reference","guarded","reference_filtered","guarded_filtered"):
        a[mode]=np.array([1,2])
        b[mode]=np.array([1,3,4])
    group,change,*_=t.changes(None,dict(of=a,oh=b),None)
    assert group["changed_membership"]==3 and group["shared"]==2
    assert change["gained"]==2 and change["lost"]==1 and change["shared"]==1


def test_missing_scope_and_native_filter():
    sp=np.array([0,1,2,0,1])
    r=Reference("SwissTrees",[(0,0,1,1,0),(0,0,2,1,0),(0,0,4,0,0),
                              (0,1,2,1,0),(0,2,-1,1,0)],sp)
    meta=dict(family=np.zeros(5,int),size=np.array([5]),richness=np.array([3]),numbers=np.array([0]))
    oh=t.Outcome(r,pairs=np.array([1]))
    of=t.Outcome(r,pairs=np.array([1,2,4]))
    mcl=t.Outcome(r,groups=meta["family"])
    data=dict(groups=np.array([0,0,2,2,2]),reference=np.array([1,2,4]),reference_filtered=np.array([1]))
    candidate=np.array([0,0,1,1,1])
    control=dict(phy=(oh,of),seq=(None,mcl))
    score,alloc=t.analyze(r,control,candidate,meta,dict(of=data))
    summary={(a["mode"],a["scope"]):a for a in alloc}
    key="OF_only_outside_candidate"
    assert summary["reference",key]["retained"]==1
    assert summary["reference_filtered",key]["retained"]==0
    assert summary["groups","all"]["n"]==4
    assert summary["groups","all"]["eligible"]==3
    assert score[-1]["fp"]==0
    data["reference_filtered"]=np.array([2])
    with pytest.raises(ValueError):
        t.analyze(r,control,candidate,meta,dict(of=data))
