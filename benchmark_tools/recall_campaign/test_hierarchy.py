import numpy as np
import pytest
from hierarchy import infer,affinity,matches,postorder,traverse


def test_unique_lineages_and_missing_members():
    v = np.array([[.8,.8],[.9,.1],[0.,0.]])
    assert list(matches(v))==[(1,0,pytest.approx(1-.8/.9),.9)]
    assert not list(matches(np.ones((3,3))))
    assert not list(matches(np.zeros((1,1))))
    a = affinity(v,[0,1],[0],"balanced")
    assert np.allclose(a,[[.8],[.45]])


def test_clade_merge_blocks_duplicates_and_unresolved_guesses():
    guide = [(3,[0,1]),(4,[2,3])]
    sp = np.array([0,1,2,1])
    w = np.array([[0,.8,0,.5],[.8,0,.9,0],[0,.9,0,.4],[.5,0,.4,0.]])
    for kind in ("peak","balanced"):
        path,events = infer(guide,sp,w,kind)
        assert path.tolist()==[0,0,0,3]
        assert len(events)==2 and events[-1][3]<=events[-1][2]
        unresolved,_ = infer([(3,[0,1,2])],sp,w,kind)
        assert len(np.unique(unresolved))==4


def test_lca_recursion_covers_all_cross_paths():
    lca=np.array([[0,3,4,3,4],[3,1,4,3,4],[4,4,2,4,4],[3,3,4,3,4],[4,4,4,4,4]])
    assert postorder(lca,3)==[(3,[0,1]),(4,[2,3])]
    z=dict(sp=np.arange(3),membership=np.zeros(3,int),lca=lca,keys=np.array([1,5]),
           forward=np.ones(2),reverse=np.ones(2),tree=np.array([],int),rbh=np.array([],int))
    for _, answer in traverse(z):
        assert answer["keys"].tolist()==[1,2,5] and answer["direct"].tolist()==[True,False,True]
        assert np.all(answer["floor"]==1)
