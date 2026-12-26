from itertools import combinations

import numpy as np
import pytest

from relation_paths import paths, scan


def independent(graph):
    out = np.zeros((4,len(graph),len(graph)),np.int64)
    for vs in combinations(range(len(graph)),4):
        degree = {x:sum((graph[x]>>y)&1 for y in vs) for x in vs}
        if sorted(degree.values()) != [1,1,2,2]:
            continue
        for x,y in combinations(vs,2):
            if (graph[x]>>y)&1:
                k = 0 if degree[x] == degree[y] == 2 else 1
            else:
                k = 2 if degree[x] == degree[y] == 1 else 3
            out[k,x,y] += 1
            out[k,y,x] += 1
    return out


def test_all_five_vertex_graphs():
    for i in range(1024):
        graph = [0]*5
        for bit,(x,y) in enumerate(combinations(range(5),2)):
            if i & (1<<bit):
                graph[x] |= 1<<y
                graph[y] |= 1<<x
        np.testing.assert_array_equal(np.array(paths(graph)),independent(graph))


def test_isolated_and_joined_contexts_multiple_machine_words():
    roots = np.tile([3,8],40)
    sp = np.arange(80)
    sp[6] = sp[0]
    pairs = np.array([2,2*80+4,4*80+6,7*80+73,73*80+75,75*80+77])
    out, data = scan(roots,pairs,sp)
    assert out["paths"] == 2
    assert out["existing"] == 6
    assert out["same_species"] == 1
    assert out["possible"] == 5
    assert len(data) == 12
    with pytest.raises(ValueError):
        scan(roots,pairs[::-1],sp)
    with pytest.raises(ValueError):
        scan(roots,np.r_[1,pairs],sp)
    with pytest.raises(ValueError):
        scan(roots,np.r_[2,6,pairs[1:]],sp)


def test_star_is_not_a_four_vertex_path():
    g = np.zeros(10,int)
    info, data = scan(g,np.arange(1,10),np.arange(10))
    assert not info["paths"]
    assert not len(data)
