import numpy as np
import transfer_consensus as t


def test_labels_do_not_determine_membership():
    assert t.representatives(np.array([1,1,0,2,0])).tolist()==[0,0,2,3,2]


def test_keeps_both_original_and_unrelated_proposals(monkeypatch):
    g = np.arange(7,dtype=np.int32)
    prior = np.array([1],dtype=np.int64)
    def mock(g,sp,within,*args):
        assert len(within)==0
        return g,np.array([2,17,33]),3
    monkeypatch.setattr(t,"propose",mock)
    new,added,joins,detail = t.guarded(g,g,prior,None,None,{})
    assert (new[0]!=new[2] and new[4]==new[5] and added.tolist()==[33] and joins==1)
    assert detail==dict(crossing=1,protected=2,excluded=2)
