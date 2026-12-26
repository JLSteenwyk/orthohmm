import numpy as np
from marker_support import minimum_support, independent, cliques


def test_redundancy_requires_connectivity_after_two_source_deletions():
    sources = [[[0,1]],[[2,3]],[[0,1]],[[2,3]],[[0,1]],[[2,3]],[[1,2]]]
    assert minimum_support(4, sources) == (1,3)
    assert minimum_support(4, sources + [[[0,3]],[[1,3]]]) == (3,4)
    assert minimum_support(4, [[[0,1],[2,3]]]) == (0,1)


def test_marker_pseudoreplication_and_alternatives():
    markers = [[0,1], [2,3], [4,5]]
    result = independent(markers, np.array([0,1,1,2,2,3]), np.arange(6))
    assert len(result) == 1
    x = np.array([0,1,1,2])
    y = np.array([1,0,2,1])
    clq, order = cliques(np.arange(3), (x,y,np.ones(4)), np.full(3,200))
    assert clq == [[0,1]] and len(order) == 2
