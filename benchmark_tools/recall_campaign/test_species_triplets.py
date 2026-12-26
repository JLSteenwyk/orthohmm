from itertools import combinations

import numpy as np
import pytest

from relation_paths import paths
from species_triplets import decomposition, scan


def test_module_single_edge_insertability_exhaustive():
    n = 5
    for bits in range(1024):
        graph = [0]*n
        adj = np.full((n,n),-1)
        for i,(x,y) in enumerate(combinations(range(n),2)):
            if bits&(1<<i):
                adj[x,y] = adj[y,x] = i
                graph[x] |= 1<<y
                graph[y] |= 1<<x
        if paths(graph)[0].any():
            with pytest.raises(ValueError):
                decomposition(adj,np.arange(n),n)
            continue
        node, clear, safe = decomposition(adj,np.arange(n),n)
        for x,y in combinations(range(n),2):
            if adj[x,y] >= 0:
                assert node[x,y] < 0
                continue
            changed = graph.copy()
            changed[x] |= 1<<y
            changed[y] |= 1<<x
            assert safe[x,y] == (not paths(changed)[0].any())
            assert clear[x,y]
            assert node[x,y] >= 0 and node[x,y] != node[y,x]


def test_path_guides_and_paralogous_witnesses():
    # x,y unrelated in the graph but both linked to two copies of species z.
    g = np.zeros(4,int)
    keys = np.array([2,3,6,7])
    sp = np.array([0,1,2,2])
    for column,(a,b) in enumerate([(0,1),(0,2),(1,2),(None,None)]):
        lca = np.full((3,3),4)
        np.fill_diagonal(lca,np.arange(3))
        if a is not None:
            lca[a,b] = lca[b,a] = 3
        counts, data, roles = scan(g,keys,sp,lca)
        assert counts["triples"] == 2
        assert len(data) == 1 and data[0,0] == 1
        assert data[0,5+column] == 2 and data[0,9+column] == 1
        assert (roles[:2,column] == 1).all()
        assert data[0,4] == 1
        assert counts["conflict"] == (2 if column in (1,2) else 0)


def test_sibling_clash():
    # join of two duplicated components to a common fifth vertex
    mat = np.full((5,5),-1)
    for u,v in [(0,1),(2,3),(4,0),(4,1),(4,2),(4,3)]:
        mat[u,v] = mat[v,u] = 0
    _, clear, safe = decomposition(mat,np.array([0,1,0,2,3]),4)
    assert not clear[1,3] and not safe[1,3]
    assert not safe[0,2]
