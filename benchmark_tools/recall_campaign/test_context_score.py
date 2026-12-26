import numpy as np
import pytest

from context_score import join, hit_count, masks, proposals


def test_join_without_closure_or_split():
    g = np.array([0,0,1,2,4,4,6])
    merged, joins = join(g, np.array([1,2,2]), np.array([0,1,1]))
    assert merged.tolist() == [0,0,0,0,4,4,6]
    assert joins == 2
    with pytest.raises(ValueError):
        join(g, np.array([1]), np.array([1]))


def test_intersected_evidence_preserves_cross_pairs_and_sparse_ids():
    # Leaders 0->1 and 1->0 are decisive; 1->3 is a tie, 3->1 has a 15% gap.
    h = dict(offset=np.array([0,1,3,3,4,4]), target=np.array([1,0,3,1]),
             score=np.full(4, 100.), runner=np.array([23.,0.,100.,85.]))
    g = np.array([0,1,1,2,3])
    ctx = dict(raw=np.array([0,0,0,1,1]), block=np.array([0,0,0,0,1]),
               regime=np.array([1,0]))
    state = dict(keys=np.array([1,8]), tags=np.array([15,3]), roots=ctx["block"],
                 intact=np.ones(5,bool), protected=np.arange(5)<3)
    x, y = np.divmod(state["keys"], 5)
    assert hit_count(x,y,h,5).tolist() == [2,1]
    nom = dict(x=np.array([1]), y=np.array([2]))
    attrs = masks(ctx, state, g, h, nom)
    observed = {k:(labels, extra.tolist(), n) for k,labels,extra,n,_ in proposals(state,g,attrs)}
    assert len(observed) == 126
    assert observed["combined.intact.guarded.joint"][0].tolist() == [0,0,0,0,3]
    assert observed["small.intact.agree.one"][1:] == ([1,8],2)
    assert observed["small.intact.agree.both"][1:] == ([1],1)
    assert observed["small.intact.guarded.vote"][1:] == ([8],1)
    assert observed["small.intact.guarded.raw"][1:] == ([1],1)
    assert observed["small.protected.guarded.one"][1:] == ([1],1)
    assert observed["large.intact.agree.joint"][1:] == ([],0)
    assert observed["combined.intact.high.joint"][1:] == ([1],1)
    partial = {**ctx, "raw": np.array([0,0,1,1,1])}
    assert not masks(partial,state,g,h,nom)[2][-1]["raw"].any()
