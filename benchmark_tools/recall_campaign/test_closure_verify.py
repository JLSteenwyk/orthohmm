import numpy as np
import pytest

from closure_verify import connected, model


def balanced():
    return np.array([[0,4,6,6,4,6,6],[4,1,6,6,4,6,6],[6,6,2,5,6,5,6],
                     [6,6,5,3,6,5,6],[4,4,6,6,4,6,6],[6,6,5,5,6,5,6],
                     [6,6,6,6,6,6,6]],np.int32)


@pytest.mark.parametrize("seed",range(4))
def test_balanced_graph_and_permutation(seed):
    guide = balanced()
    sp = np.arange(28,dtype=np.int32)%4
    n = len(sp)
    rng = np.random.default_rng(seed)
    x,y = np.nonzero(np.triu(rng.random((n,n))<.06,1)&(sp[:,None]!=sp))
    pairs = x*n+y
    full,_,tree,_ = model.complete(sp,guide,pairs,n*n)
    assert sum(t["cross"] for t in connected(sp,guide,pairs,full,tree))==len(full)
    order = rng.permutation(n)
    perm = np.argsort(order)
    def recode(keys):
        a,b = np.divmod(keys,n)
        return np.sort(np.minimum(perm[a],perm[b])*n+np.maximum(perm[a],perm[b]))
    other,_,_,_ = model.complete(sp[order],guide,recode(pairs),n*n)
    assert np.array_equal(other,recode(full))


def test_implied_edge_required_but_nonlocal_link_not_allowed():
    sp = np.arange(4,dtype=np.int32)
    links = np.array([1,6])
    with pytest.raises(ValueError,match="invented"):
        list(connected(sp,balanced(),links,links,links))
    with pytest.raises(ValueError,match="invented"):
        list(connected(sp,balanced(),links,np.array([1,2,3,6]),links))
