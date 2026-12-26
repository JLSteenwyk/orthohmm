import numpy as np
import pytest
from marker_support import minimum_support
from partial_markers import mincut,roster


def test_hyperedges_count_once_per_declared_marker():
    r = np.random.default_rng(7334)
    for n in range(3,10):
        for _ in range(3):
            spans = [r.choice(n,r.integers(2,n+1),replace=False) for _ in range(12)]
            assert mincut(n,spans)==minimum_support(n,[[s] for s in spans])[0]
    assert mincut(5,[[0,1,2],[3,4]])==0
    assert mincut(5,[range(5)]*3)==3
    with pytest.raises(ValueError):
        mincut(5,[[0,0]])


def test_duplicates_masked_out_not_cherry_picked():
    sp = np.array([0,1,2,3,3,0,1,2,3])
    clusters = [list(range(5)),list(range(5,9))]
    assert roster(clusters,sp,sp+30,True)[0]==[[5,6,7,8],[0,1,2]]
    assert roster(clusters,sp,sp+30,False)[0]==[[5,6,7,8]]
    assert not roster([],sp,sp+30,True)[1]["admissible"]
