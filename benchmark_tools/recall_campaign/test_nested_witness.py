import numpy as np
import pytest
from nested_witness import assemble

# ((0,1),(2,3)),4
TREE = np.array([[0,5,7,7,8],[5,1,7,7,8],[7,7,2,6,8],[7,7,6,3,8],[8,8,8,8,4]])


def test_copies_at_one_split_do_not_count_twice_and_outgroup_is_excluded():
    sp = np.array([0,2,1,1,3,4])
    pairs = np.array([2,3,4,5,8,9,10,11])
    z,_ = assemble(np.zeros_like(sp),sp,TREE,pairs)
    i, = np.flatnonzero(z["keys"]==1)
    assert z["votes"][i]==3 and z["possible"][i]==3
    assert z["left"][i]==z["right"][i]==1
    assert z["open_slots"][i]==2
    with pytest.raises(ValueError):
        assemble(np.zeros_like(sp),sp,TREE,pairs[::-1])


def test_alternate_ortholog_conflict_and_unresolved_node():
    sp = np.array([0,2,1,1,2])
    g = np.zeros_like(sp)
    z,_ = assemble(g,sp,TREE,np.array([2,3,7,19]))
    i, = np.flatnonzero(z["keys"]==1)
    assert (z["votes"][i],z["blocked"][i],z["possible"][i])==(1,1,2)
    t = TREE.copy()
    t[0,1]=t[1,0]=7
    z,_ = assemble(g,sp,t,np.array([2,3,7,19]))
    assert 1 not in z["keys"]


def test_all_candidate_keys_against_independent_nested_triplets():
    sp = np.array([0,1,2,3,1,4,3,0,2])
    n = len(sp)
    g = np.zeros(n,int)
    rng = np.random.default_rng(61125)
    for _ in range(60):
        adjacency = np.triu((rng.uniform(size=(n,n))<.45)&(sp[:,None]!=sp[None,:]),1)
        keys = np.flatnonzero(adjacency)
        adjacency = adjacency|adjacency.T
        expected = {}
        for i in range(n):
            for j in range(i+1,n):
                if adjacency[i,j] or sp[i]==sp[j]:
                    continue
                shared = np.flatnonzero(adjacency[i]&adjacency[j])
                root = TREE[sp[i],sp[j]]
                levels = [set(TREE[sp[v],sp[shared]]) for v in (i,j)]
                support = tuple(len({s for s in side if s<root}) for side in levels)
                if sum(support):
                    expected[i*n+j] = support
        result,_ = assemble(g,sp,TREE,keys)
        assert dict(zip(result["keys"],zip(result["left"],result["right"])))==expected
    with pytest.raises(ValueError):
        assemble(g,sp,TREE[:-1],np.array([1]))
    with pytest.raises(ValueError):
        assemble(g,sp,-TREE,np.array([1]))
