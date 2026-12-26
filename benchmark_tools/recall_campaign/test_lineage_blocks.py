import dendropy
import numpy as np
import pytest

from lineage_blocks import traversal,blocks,taxon_weights,contrasts,match,extract


def make(data,n):
    t = dendropy.Tree.get(data=data,schema="newick",rooting="force-rooted")
    return traversal(t,{str(i):i for i in range(n)})


def test_prune_and_assign():
    post = make("((((0,1),4),2),(3,5));",6)
    assert blocks(post,[1,1,2,1,0,2])==([[0,1],[3]],[[2],[5]])
    with pytest.raises(ValueError):
        blocks(post,[1,0,1,1,1,1])
    post = make("(0,(1,2,3),4);",5)
    assert blocks(post,[0,1,2,1,0])==([[1],[3]],[[2]])


def test_equal_taxa():
    a,p,w,n = taxon_weights([[0,1,2],[3]],np.array([1,1,0,0]))
    assert list(p)==[0,0,0,1] and list(n)==[2,1]
    assert np.allclose(w,[.25,.25,.5,1.])


def test_contrasts_and_ties():
    # Additive terminal effects reverse one raw preference.
    mat = np.array([[.8,.9],[.3,.7]])
    r,c = contrasts(mat)
    assert np.count_nonzero(r>0)==1
    assert np.array_equal(c>0,np.eye(2,dtype=bool))
    for s in [np.ones((2,3)),np.full((3,1),.1)]:
        a,b = contrasts(s)
        assert not (a>1.e-10).any() and not (b>1.e-10).any()
    r,c = contrasts(np.array([[.6]]))
    assert r.item()==.6 and c.item()==0.


def test_blocks_unique_lca():
    post = make("(((0,1),2),3);",4)
    sp = np.arange(4)
    lca = np.array([[0,4,5,6,4,5,6],[4,1,5,6,4,5,6],[5,5,2,6,5,5,6],
                    [6,6,6,3,6,6,6],[4,4,5,6,4,5,6],[5,5,5,6,5,5,6],[6]*7])
    order = [(4,[0,1]),(5,[4,2]),(6,[5,3])]
    rows,n,m = extract(post,sp,lca,order,np.ones((4,4)))
    assert n==6 and m==3 and len(rows)==3
    assert sorted((x,y) for r in rows for x,y in zip(r["x"],r["y"]))==[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    assert sorted(r["larger"][0] for r in rows)==[1,2,3]
    assert extract(post,sp,lca,[(6,[4,2,3])],np.ones((4,4)))==([],0,0)


def test_pooled_predictions_are_invariant_to_copy_order():
    m = np.array([[0,.9,.8,.1],[.9,0,.7,.1],[.8,.7,0,.7],[.1,.1,.7,0]])
    sp = np.array([0,0,1,1])
    a = match(make("(((0,1),2),3);",4),sp,m,sp+1)[0]
    b = match(make("(3,(2,(1,0)));",4),sp,m,sp+1)[0]
    assert all(np.array_equal(a[k],b[k]) for k in a)
    assert list(a["y"])==[2,2]
