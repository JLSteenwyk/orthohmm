import numpy as np
import pytest
from guide_matrix import all_scores,en,shuffled,checkpoint_scores
from test_spaced_search import batch


def test_blocked_guide_scores_match_query_major_and_control():
    if not en.is_c_available():
        pytest.skip("native test")
    seq = np.random.default_rng(53)
    db = batch([seq.integers(0,21,size=n) for n in (84,112,103,76,150)])
    db.offsets = db.offsets[::-1].copy()
    db.lengths = db.lengths[::-1].copy()
    null = shuffled(db,seq)
    for off,n in zip(db.offsets,db.lengths):
        np.testing.assert_array_equal(np.sort(db.flat_sequences[off:off+n]),
                                      np.sort(null.flat_sequences[off:off+n]))
    mat,bg = en.get_matrix("BLOSUM62"),en.get_background_freqs("BLOSUM62")
    lib = en.build_profiles_batch(db,mat,bg)
    xy = np.array([(a,b) for a in range(5) for b in range(5)],np.int32)
    for case in (db,null):
        result = all_scores(lib,case,3,6)
        got = en._score_block(db,case,xy,mat,bg,64,1,False).reshape(5,5)
        np.testing.assert_array_equal(got,result)

def test_checkpoint_uses_geometric_length_not_self_score_or_integer_product():
    length = np.array([75000,120000,0],np.int32)
    first = np.array([0,0,1])
    second = np.array([0,1,2])
    score = np.array([[51,12,0],[2,900,0],[0,0,0]],np.int16)
    np.testing.assert_array_equal(checkpoint_scores(score,first,second,length),
                                  [51/75000,12/np.sqrt(75000.*120000),0])
