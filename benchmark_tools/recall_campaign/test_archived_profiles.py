import numpy as np
import archived_profiles as a


def test_balanced_order():
    methods = a.order()
    assert len(methods)==12
    blocks = [methods[i:i+3] for i in range(0,12,3)]
    assert all(set(item)=={"stock","direct","sentinel"} for item in blocks)
    for x in set(methods):
        for y in set(methods)-{x}:
            assert sum(k.index(x)<k.index(y) for k in blocks)==2


def test_returned_profiles():
    alphabet = np.arange(256,dtype=np.uint8)
    q = a.score.layout.SpeciesSequences("test",["a","b"],alphabet,np.array([0,90]),np.array([90,166],np.int32))
    engine = a.score.layout.engine
    m,b = engine.get_matrix("BLOSUM62"),engine.get_background_freqs("BLOSUM62")
    for fn in (a.direct,a.emission_pair.proposed):
        assert a.emission_pair.fingerprints(engine.build_profiles_batch(q,m,b))==a.emission_pair.fingerprints(fn(q,m,b))
