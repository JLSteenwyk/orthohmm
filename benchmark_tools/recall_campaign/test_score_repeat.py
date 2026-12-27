from types import SimpleNamespace as NS

import numpy as np
import pytest

import score_repeat as s
from profile_stages import BlockCheck


def test_compare_checks_each_key():
    x = dict(choice=np.array([1,2,3],np.int32),values=np.array([.5,.25]))
    a = s.sums(x)
    x["values"][0] = .25
    assert s.disagreement(a,s.sums(x))==["values"]
    x.pop("values")
    with pytest.raises(ValueError):
        s.disagreement(a,s.sums(x))


def test_stage_isolation(tmp_path):
    values = np.array([32,28,45],np.int32)
    probe = BlockCheck(dict(expected=values),tmp_path,True,None)
    score = probe.monitor(probe.score,"score")
    blk = probe.monitor(lambda:score(*([None]*8),[1,2]),"block")
    first = blk()
    assert first.tolist()==[32,28] and not np.shares_memory(values,first)
    assert [r["phase"] for r in probe.rows]==["block","score","score","block"]
    assert score(*([None]*8),[3]).tolist()==[45]
    values[2] = 0
    with pytest.raises(ValueError,match="Independent reference"):
        probe.observe("score","end")
    assert np.array_equal(np.load(tmp_path/"expected.npy"),values)


def test_full_trial_checks_and_stops(monkeypatch,tmp_path):
    a = dict(expected=np.array([1,2],np.int32),pending=np.array([[0,-1],[0,-1]]),
             norm=np.array([[.75,0],[.875,0]]),values=np.array([[.5,0],[1e-6,0]]))
    def score(q,db,m,threads,sizes,pending):
        p = np.array([[0,0],[1,0]],np.int32)
        ids = np.arange(2)
        s.layout.engine.batch_viterbi_multipair_c(None,None,None,None,ids,None,None,ids,p,n_threads=threads)
        return NS(query_indices=ids,target_indices=p[:,1],scores=a["norm"][:,0],evalues=a["values"][:,0])
    def native(*_,**kwargs):
        if corrupt:
            a["values"][0,0] = 0
        return np.array([1,2],np.int32)
    corrupt = False
    monkeypatch.setattr(s.layout.engine,"batch_viterbi_multipair_c",native)
    monkeypatch.setattr(s.layout.mt,"_score",score)
    monkeypatch.setattr(s,"STEPS",1)
    steps,row = s.trial(0,(None,None,None,a),4,tmp_path)
    assert len(steps)==1 and row["tested"]==2 and row["significant"]==1
    corrupt = True
    with pytest.raises(ValueError,match="Data mismatch"):
        s.trial(0,(None,None,None,a),4,tmp_path)
    assert (tmp_path/"disagreement.json").is_file()
