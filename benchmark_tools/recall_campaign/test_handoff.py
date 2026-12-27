import numpy as np
import pytest

from handoff import app,boundaries,engine,receive,reconstruct


def example():
    def pair(name,ids):
        flat = np.zeros(len(ids)*100,np.uint8)
        return engine.SpeciesSequences(name,ids,flat,100*np.arange(len(ids)),np.full(len(ids),100,np.int32))

    store = engine.SequenceStore({"Y":pair("Y",["a","c"]),"X":pair("X",["d","b"])})
    names = list("abcd")
    hits = (np.array([1,3,1,0,2]),np.array([3,2,0,3,3]),np.array([1.5,2.,1.,1.,1.]))
    return store,names,hits


def test_recover_species_local_ids_and_restore_canonical_qt_with_empty_batch():
    store,names,hits = example()
    ids,pairs = reconstruct(store,names,hits,"BLOSUM62",1e-4)
    assert list(pairs["X","Y"].query_indices)==[0,1]
    assert list(pairs["X","Y"].target_indices)==[1,0]
    assert len(pairs["Y","Y"].scores)==0
    out = [((pairs[a,b],store.species[a].ids if a==b else None),"verified") for a,b in reversed(pairs)]
    raw = receive(out,"verified")
    restored = app._collect_search_hit_arrays(raw,1e-4,ids,result_order="canonical")
    assert all(np.array_equal(x,y) for x,y in zip(hits,restored,strict=True))
    with pytest.raises(ValueError,match="Incomplete"):
        receive(out[:-2],"verified")
    with pytest.raises(ValueError,match="source"):
        receive(out,"unverified")


def test_misordered_across_blocks_and_impossible_scores():
    with pytest.raises(ValueError,match="order"):
        boundaries(np.array([0,1]),2,np.array([1,0]),np.array([0,0]),1)
    store,names,hits = example()
    hits[-1][1] = .2
    with pytest.raises(ValueError,match="Unqualified"):
        reconstruct(store,names,hits,"BLOSUM62",1e-4)
    hits[-1][1] = 1.003
    with pytest.raises(ValueError,match="normalized"):
        reconstruct(store,names,hits,"BLOSUM62",1e-4)
    store.species["Y"].ids[0] = "b"
    with pytest.raises(ValueError,match="twice"):
        reconstruct(store,names,hits,"BLOSUM62",1e-4)
