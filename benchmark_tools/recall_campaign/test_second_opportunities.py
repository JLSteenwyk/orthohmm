import numpy as np
import pytest
from second_opportunities import decode


def example():
    # IDs in the packed targets, and taxa in the column order, are not sorted.
    species = np.array([0,65,1,65,2],np.int32)
    taxa = [65,0]
    ids = np.array([0,4,1,3,2],np.int32)
    queries = np.array([0,2,4],np.int32)
    masks = np.array([[1,0],[2,0],[4,2]],np.uint64)
    proposed = np.array([[3,-1],[2,0],[-1,-1]],np.int32)
    values = np.array([1.e-4,1.e-6,1.e-5])
    scores = np.array([3.,4.,5.])
    return (proposed,values,scores),ids,queries,taxa,masks,species


def test_columns_at_threshold_and_beyond_sixty_four_taxa():
    choice, accepted, requests, significant = decode(*example())
    assert choice.tolist() == [[3,-1],[1,0],[-1,-1]]
    assert accepted.tolist() == [[False,False],[True,True],[False,False]]
    assert requests.tolist() == [2,2]
    assert significant.tolist() == [4.,5.]


def test_check_assignment_taxon_and_eligibility():
    block,*args = example()
    block[0][0,0] = 4
    with pytest.raises(ValueError, match="eligible"):
        decode(block,*args)
    block,*args = example()
    args[-2][0,1] = 2
    with pytest.raises(ValueError, match="eligible"):
        decode(block,*args)
    block,*args = example()
    block[1][0] = np.nan
    with pytest.raises(ValueError, match="block"):
        decode(block,*args)
