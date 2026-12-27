import numpy as np
import pytest
import clade_maps as c
from test_closure_verify import balanced


def exact(sp,guide,ix,edges):
    x,y = np.nonzero(np.triu(sp[:,None]!=sp,1))
    n = len(sp)
    keys = x*n+y
    labels,sums = c.represent(ix,sp,guide,edges)
    output = keys[c.available(ix,labels,sp,guide,x,y)]
    full,_,_,_ = c.f.cl.complete(sp,guide,edges,n*n)
    assert np.array_equal(output,full)
    assert sums.sum()==len(full)
    return labels


def test_every_graph_four_genes():
    sp = np.array([2,3,0,1],np.int32)
    guide = balanced()
    ix = c.indexing(sp,guide)
    x,y = np.triu_indices(4,1)
    for value in range(64):
        exact(sp,guide,ix,(x*4+y)[(value & (1<<np.arange(6)))>0])


@pytest.mark.parametrize("trial",range(4))
def test_guide_placement_and_isolates(trial):
    rng = np.random.default_rng(trial)
    sp = rng.permutation(np.arange(30,dtype=np.int32)%4)
    # Make the two cherries non-contiguous in numeric ID order.
    m = [3,1,2,0,4,5,6]
    guide = np.argsort(m).astype(np.int32)[balanced()[m][:,m]]
    ix = c.indexing(sp,guide)
    x,y = np.nonzero(np.triu(sp[:,None]!=sp,1)&(rng.random((30,30))<.12))
    keys = x*30+y
    labels = exact(sp,guide,ix,keys)
    assert np.array_equal(c.represent(ix,sp,guide,keys[::-1])[0],labels)
    with pytest.raises(ValueError):
        c.available(ix,labels,sp,guide,np.arange(5),np.arange(5))
    with pytest.raises(ValueError):
        c.represent(ix,sp,guide,np.array([0]))


def test_excluding_prior_components_and_dirty_links():
    raw = np.array([1,2,3,6,7,11])
    dirty = np.array([True,False,False,False])
    atoms = np.array([0,1,1,3])
    assert list(c.eligible(raw,4,dirty,atoms))==[7,11]
    with pytest.raises(ValueError):
        c.eligible(raw[::-1],4,dirty,atoms)
