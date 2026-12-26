import numpy as np
import pytest
from marker_tree import select, taxa_keys


def test_marker_identity():
    sp = dict(a=1,b=2,c=1,d=2)
    assert len(select([["b","a"],["c","d"]],sp,{1,2})) == 2
    for bad in ([["a","c"]], [["a","b"],["b","c"]], [["a"]]):
        with pytest.raises(ValueError):
            select(bad,sp,{1,2})


def test_cross_component_not_cross_species():
    x = np.array([0,1,1,2])
    comp = np.array([0,0,2])
    keys = np.array([1,2,3,7])
    assert taxa_keys(x,comp,keys).tolist() == [3,7]
