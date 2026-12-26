from types import SimpleNamespace
import numpy as np
import pytest

import geometry_cost as g


def test_blind_sample():
    observed=list(g.design([2915]*14))
    assert len({i for i,j,a,b in observed})==len({j for i,j,a,b in observed})==12
    for p in range(4):
        assert all(sum(b[p]==arm for i,j,a,b in observed)==3 for arm in g.ARMS)
    for i,j,a,b in observed:
        assert i!=j and len(a)==len(set(a))==512
    assert len(next(g.design([14]*12))[2])==14
    with pytest.raises(ValueError):
        next(g.design([12]*10))


def test_activation():
    g.warm()


def test_changed_candidates_and_scores():
    def hit(x=1,y=0):
        return SimpleNamespace(query_indices=np.array([0,0]),target_indices=np.array([y,1]),
            scores=np.array([x,1]),evalues=np.array([1e-6,1.]))
    with pytest.raises(ValueError):
        g.activity(hit(),hit(1,2),False)
    with pytest.raises(ValueError):
        g.activity(hit(),hit(2),True)
    assert g.activity(hit(),hit(2),False)["changed_prior"]==1


def test_subset_matches_target(tmp_path):
    sp=np.array([0,0,1,1])
    a=np.array([0,1,0,1,3,3])
    b=np.array([1,3,2,0,0,2])
    for k,v in (("queries",a),("targets",b),("scores",np.arange(6))):
        np.save(tmp_path/f"hit_{k}.npy",v)
    k,s=g.unique(*g.archived(tmp_path,sp,np.array([1,-1,-1,0])))
    assert list(k)==[2,12] and list(s)==[2,4]
    with pytest.raises(ValueError):
        g.unique(np.array([3,3]),np.array([2,2]))
