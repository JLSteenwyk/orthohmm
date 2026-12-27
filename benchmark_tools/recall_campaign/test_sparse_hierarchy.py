import numpy as np
import pytest
from scipy.sparse import csr_matrix
from Bio.Phylo.Newick import Clade, Tree

from graft import ancestral_table
import hierarchy
import sparse_hierarchy as sh


def tree(n,branches):
    names = {i:str(i) for i in range(n)}
    nodes = [Clade(name=s) for s in names.values()]
    while len(nodes)>1:
        parents = []
        if branches==1:
            nodes[-2:] = [Clade(clades=nodes[-2:])]
        else:
            for i in range(0,len(nodes),branches):
                child = nodes[i:i+branches]
                parents.append(Clade(clades=child) if len(child)>1 else child[0])
            nodes = parents
    return ancestral_table(Tree(root=nodes[0]),names)


def compare(sp,lca,adj,metric):
    guide = hierarchy.postorder(lca,int(sp.max()+1))
    expected,records = hierarchy.infer(guide,sp,adj,metric)
    n = len(sp)
    correct = {}
    for x,y,gap,floor,value in records:
        for i in x:
            for j in y:
                correct[min(i,j)*n+max(i,j)] = [gap,floor,value]
    result = sh.infer(sp,sh.buckets(sp,lca,csr_matrix(adj)),metric)
    np.testing.assert_array_equal(result["lineage"],expected)
    pairs,event = sh.pairs(result)
    np.testing.assert_array_equal(pairs,sorted(correct))
    for col,tag in enumerate(("gap","floor","affinity")):
        np.testing.assert_allclose(result[tag][event],[correct[k][col] for k in pairs],atol=1e-12,rtol=1e-12)


@pytest.mark.parametrize("metric",["peak","balanced"])
@pytest.mark.parametrize("branch",[1,2,3])
def test_reproduces_dense(metric,branch):
    rng = np.random.default_rng(887)
    for ns in (2,4,6,10,12):
        for extra in (0,1,15):
            sp = np.concatenate([np.arange(ns),rng.integers(ns,size=extra)]).astype(np.int32)
            rng.shuffle(sp)
            lca = tree(ns,branch)
            for p in (0.,.1,.8):
                a = rng.integers(1,7,(len(sp),len(sp)))*1.
                a = np.triu(a*(rng.random(a.shape)<p),1)
                compare(sp,lca,a+a.T,metric)


def test_nonbinary_and_invalid():
    sp = np.arange(3,dtype=np.int32)
    a = csr_matrix(np.ones((3,3)))
    z = sh.buckets(sp,tree(3,3),a)
    assert len(sh.infer(sp,z,"balanced")["a"])==0
    with pytest.raises(ValueError):
        sh.infer(sp,z,"other")
    with pytest.raises(ValueError):
        sh.buckets(sp,tree(2,2),a[:2])
