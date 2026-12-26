import numpy as np
import pytest
from numba import get_num_threads,set_num_threads

from copy_replay import consensus,align
from test_profile_columns import reference
from profile_columns import get_matrix


@pytest.mark.parametrize("width",[0,2,7,80])
def test_compact_consensus_matches_full_tables(width):
    rng = np.random.default_rng(521)
    length = np.array([3,19,27,33,5,6],np.int32)
    seq = rng.integers(0,5,size=length.sum(),dtype=np.uint8)
    offset = np.r_[0,np.cumsum(length)[:-1]]
    pairs = np.array([(a,b,d) for a,b in [(0,1),(1,2),(1,3),(4,5)]
                      for d in [-30,-10,0,3,20,100]],np.int32)
    matrix = np.ascontiguousarray(get_matrix("BLOSUM62"))
    got = consensus(seq,length,offset,pairs,matrix,width)
    for (a,b,j),score in zip(pairs,got):
        left = seq[offset[a]:offset[a]+length[a]]
        right = seq[offset[b]:offset[b]+length[b]]
        assert tuple(score)==reference(left,right,j,width,lambda u,v:64*int(matrix[u,v]))


def test_compact_consensus_invalid_residue_rejected():
    data = dict(length=np.array([1,1]),offset=np.array([0,1]),seq=np.array([20,1],np.uint8))
    z = dict(a=np.array([0]),b=np.array([1]),ranks=np.ones((1,4)),priority=np.ones((1,4)),
             shifts=np.zeros((1,4)),overlap=np.array([False]))
    with pytest.raises(ValueError):
        align(data,z)
