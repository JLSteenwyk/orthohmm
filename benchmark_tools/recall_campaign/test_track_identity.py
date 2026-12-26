import numpy as np
import pytest
from track_identity import apply,conflicts,warrants,job,refine


def test_symmetric_separation_not_just_a_rank():
    f = dict(keys=np.arange(16),ratio=np.zeros(16),evalue=np.full(16,.0001))
    v = np.arange(4).reshape(-1,1)
    f["ratio"][[2,8,7,13]] = .7
    assert conflicts(v,4,f).tolist()==[1]
    f["ratio"][[11,14]] = .7
    assert len(conflicts(v,4,f))==0
    f["ratio"][[11,14]] = 0
    f["evalue"][[2,8]] = .01
    assert len(conflicts(v,4,f))==0


def test_warrants_and_veto(monkeypatch):
    class Candidate:
        def __init__(self,*args):
            pass

        def __call__(self,q,t,k):
            return np.array([[2,3,-1,-1]])
    monkeypatch.setattr(job.ranking,"Rank",Candidate)
    tr = np.array([[0],[1],[2]])
    labels = np.array([0,1,2,2])
    base = dict(keys=np.array([6,7]),score=np.array([.4,.4]))
    assert warrants(None,labels,tr,base,1)[0].tolist()==[-1]
    base["score"][1] = .5
    assert warrants(None,labels,tr,base,1)[0].tolist()==[3]
    added = np.array([1,6,11])
    g = np.array([0,1,0,1])
    assert not len(apply(g,added,np.array([6]))[1])
    assert apply(g,added,added[:0])[0].tolist()==[0,0,0,0]
    with pytest.raises(ValueError):
        apply(g,added,np.array([2]))


def test_empty_or_already_accepted():
    e = np.empty(0,np.int64)
    sp = np.array([0,1])
    assert not len(refine(None,sp,sp,e,e,{},1)[1])
    assert refine(None,sp,sp,np.array([1]),e,{},1)[1].tolist()==[1]
