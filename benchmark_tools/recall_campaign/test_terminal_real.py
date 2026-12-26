import numpy as np
from orthohmm.search.sequences import SpeciesSequences
import terminal_real as real


def test_profile_mapping_matches_development_model():
    sp = np.array([0,1,0,1,1],np.int32)
    g = np.array([0,0,1,2,1],np.int32)
    rng = np.random.default_rng(736)
    seq = np.tile(rng.integers(0,20,120,dtype=np.uint8),5)
    db = SpeciesSequences("test",list("aBcde"),seq,120*np.arange(5,dtype=np.int64),
                          np.full(5,120,np.int32))
    a,b = real.trial.model.profile_data(g,sp,db)
    x,y = real.profiles(g,sp,db,1)
    assert set(x)==set(a)
    for k,v in x.items():
        np.testing.assert_array_equal(v,a[k])
    np.testing.assert_array_equal(y,b)
    assert real.closure(g,sp,2).tolist()==[1,14]
