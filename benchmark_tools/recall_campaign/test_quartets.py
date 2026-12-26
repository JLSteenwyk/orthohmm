from types import SimpleNamespace

import numpy as np
import pytest
from quartets import alignment_scores,quartet,chars
from guard_events import events
from screen_events import choices
from cross_support import stability
from orthohmm import recovery_evidence as ev


def test_gaps_and_symmetry():
    data=np.array([np.frombuffer(k,np.uint8) for k in (b"--AX",b"--AY",b"----",b"--AX")])
    scores=alignment_scores(data)
    assert np.array_equal(scores,scores.T)
    assert list(scores[0])==[0.,.5,0.,1.]
    assert np.isfinite(scores).all()


def test_two_alternative_copies_and_recent_duplicates():
    sp=np.array([0,0,1,1])
    sim=np.array([[0,.3,.8,.4],[.3,0,.4,.8],[.8,.4,0,.3],[.4,.8,.3,0.]])
    x,y=np.array([0,0]),np.array([2,3])
    hit,gap,copy,cross,direct,recent,score=quartet(sim,sp,x,y).T
    assert gap[0]>0>gap[1] and cross[0]<0<cross[1]
    assert direct[0]>0>direct[1]
    sim[0,1]=sim[1,0]=sim[2,3]=sim[3,2]=.95
    out=quartet(sim,sp,x,y)
    assert (out[:,5]>0).all() and (out[:,3]<0).all()


def test_single_copy_or_tied():
    v=quartet(np.array([[0.,.6],[.6,0.]]),np.arange(2),np.array([0]),np.array([1]))
    assert v[0,1]>0 and v[0,3]<0
    v=quartet(np.ones((4,4)),np.array([0,0,1,1]),np.array([0]),np.array([2]))
    assert v[0,1]==v[0,3]==v[0,4]==0


def test_alignment_token_order_and_ungapped_integrity(tmp_path):
    for folder in ("candidate_fastas","alignments"):
        directory=tmp_path/folder
        directory.mkdir()
        (directory/"m").write_text(">g00000000\nCV\n>g00000001\nAA\n")
    names=["z","a"]
    data=chars(tmp_path,"m",[0,1],names)
    assert data[0].tobytes()==b"AA"
    (tmp_path/"alignments/m").write_text(">g00000000\nCV\n>g00000001\nAV\n")
    with pytest.raises(ValueError):
        chars(tmp_path,"m",[0,1],names)


def test_event_projection_separates_same_species_and_root_conflicts():
    ids={g:i for i,g in enumerate("abc")}
    sp=np.array([0,1,1])
    leaves=[SimpleNamespace(event="leaf",genes=[g],parent_node_id="d" if g=="c" else "s") for g in ids]
    s=SimpleNamespace(event="speciation",node_id="s",parent_node_id="d",genes=["a","b"],
           species=[0,1],species_overlap_count=0,branch_support=None,pair_event="speciation",
           event_confidence="high",mapping_conflict=False)
    d=SimpleNamespace(event="duplication",node_id="d",parent_node_id=None,genes=["a","b","c"],
           species=[0,1],species_overlap_count=1,branch_support=.5,pair_event="duplication",
           event_confidence="medium",mapping_conflict=True)
    rows=events([*leaves[:2],s,leaves[2],d],ids,sp,3,np.array([0,0,0]))
    assert list(rows["keys"])==[1,2] and list(rows["codes"])==[1,3]
    assert rows["shadow"][1]==1
    rows=events([*leaves[:2],s,leaves[2],d],ids,sp,3,np.array([0,0,1]))
    assert list(rows["keys"])==[1]


def test_cross_support_does_not_count_intrafamily_votes():
    g=np.array([0,0,1])
    sp=np.array([0,1,2])
    hits=ev.leaders(sp,([0,0,2],[1,2,0],[50.,8.,12.]))
    votes=stability(g,np.zeros(3,int),sp,hits,np.ones(3,bool),1)
    assert list(votes[0])==[2,0,0,2,0,2,2,0]
