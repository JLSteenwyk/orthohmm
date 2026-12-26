import numpy as np
import pytest
from copy_quartets import prepare,estimate,features,score,probe


def test_quartet_inequalities():
    links = [np.array([i]) for i in [1,0,2,3]]
    assert list(prepare(links,4))==[1,2,3,6,7,11]
    assert all(estimate(.85,.7,.2,.1,.3,.5).values())
    assert not any(estimate(.5,.5,.5,.5,.5,.5).values())
    assert not estimate(.8,.6,.95,.95,.01,.03)["linear"]
    assert not estimate(.2,0.,0.,0.,0.,0.)["product"]


def test_self_and_same_species_equivalence():
    if not probe.engine.is_c_available():
        pytest.skip("C kernel required for this research screen")
    sp = np.array([0,1,2,2],np.int32)
    db = probe.secondary.SpeciesSequences("toy",["a","b","c","d"],
              np.tile(np.arange(20,dtype=np.uint8),16),np.arange(4,dtype=np.int64)*80,
              np.full(4,80,np.int32))
    links = [np.array([i]) for i in [1,0,2,3]]
    edges = prepare(links,4)
    z = score(db,sp,edges,1)
    other = probe.rescore(db,sp,edges[:-1],1)
    pos = np.searchsorted(z["keys"],other["keys"])
    assert np.all(z["ratio"]==1.) and len(z["keys"])==16
    assert np.array_equal(other["score"],z["score"][pos])
    v = features((*links,z["evalue"][[3]]),z,np.arange(4),sp,np.array([6]))
    assert v["link"][0]==1 and not v["strict"][0]
    with pytest.raises(ValueError):
        score(db,sp,np.array([1,0]),1)
