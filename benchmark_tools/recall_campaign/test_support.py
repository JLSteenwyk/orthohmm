import numpy as np
import pytest

from orthohmm import recovery_evidence as rec
import timed_results
from copied_taxa import votes,vetoes
from supported_join import trials


def test_multiple_links_and_directional_votes_differ():
    sp=np.array([0,0,1,2,2,3],np.int32)
    g=np.array([0,0,0,1,1,1],np.int32)
    h=rec.leaders(sp,([0,3],[3,0],[5.,5.]))
    groups=dict(trials(g,g,g,sp,np.ones_like(sp)*10,h,"phy"))
    assert not groups["unrestricted"].any()
    assert not groups["2_mutual"].any()
    assert np.array_equal(groups["2_multitaxon"],g)
    h=rec.leaders(sp,([0,3,2,5],[3,0,5,2],[5.]*4))
    assert not dict(trials(g,g,g,sp,np.ones_like(sp)*10,h,"phy"))["2_multitaxon"].any()


def test_support_for_all_taxa_without_reusing_copy_evidence():
    sp=np.array([0,0,1,2,2,3],np.int32)
    g=np.array([0,0,0,1,1,1],np.int32)
    h=rec.leaders(sp,([0,1,3,4,0,2,2],[3,3,0,0,2,3,4],[8.,8.,8.,8.,9.,5.,5.]))
    edge=votes(h,g)
    assert edge.tolist()==[[0,1,3,4],[3,3,0,0]]
    checks=dict(vetoes(g,np.zeros_like(g),sp,np.zeros(6,bool),edge))
    assert checks["missing_taxa"].all()
    assert checks["tree_size"].all()
    assert not checks["few_votes"].any()
    assert not checks["copy_taxa"].any()
    assert not checks["sparse_taxa"].any()


def test_distinct_timed_jobs_and_identical_search(monkeypatch):
    def record(root,**kwargs):
        return dict(dataset="ob",mode="phy",job=root.name[0],search_data=root.name[1],
                    recovery=True,output=root.name[2],partition="b",tree="t",native="all")
    monkeypatch.setattr(timed_results,"record",record)
    assert len(timed_results.audit(["1ax","2ax"],True,None))==2
    for attempts,match in ((["1ax","1ax"],"repeated"),(["1ax","2bx"],"search"),
                           (["1ax","2az"],"disagree"),([],"Empty")):
        with pytest.raises(ValueError,match=match):
            timed_results.audit(attempts,True,None)
