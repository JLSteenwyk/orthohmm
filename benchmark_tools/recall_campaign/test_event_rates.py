from collections import defaultdict
import dendropy
import numpy as np

from event_rates import opportunities,background


def test_ignore_self_and_include_all_equal_neighbors():
    links = defaultdict(list,{0:[1,2,3],1:[0],2:[0],3:[0]})
    assert background(0,links,np.ones(4,bool),np.array([9,3,7,1]),2)==(3.,3,1)
    assert background(0,links,[True,False,False,False],np.arange(4))==(0.,0,0)


def test_relabel_reorder_and_uniform_rate_scaling():
    guide = np.array([[0,4,6,6,4,6,6],[4,1,6,6,4,6,6],[6,6,2,5,6,5,6],[6,6,5,3,6,5,6],
                      [4,4,6,6,4,6,6],[6,6,5,5,6,5,6],[6,6,6,6,6,6,6]])
    path = np.array([[0,2,4,4],[2,0,4,4],[4,4,0,2],[4,4,2,0]])
    x,y = np.triu_indices(4,1)
    results = []
    for body in ("((A:1,B:1):3,(C:1,D:1):3);","((D:3,C:3):9,(A:3,B:3):9);"):
        tree = dendropy.Tree.get(data="[&R] "+body,schema="newick")
        out = opportunities(tree,"ABCD",np.arange(4),guide,path,x,y)
        assert out["strict"].all() and out["inside"].all() and np.all(out["votes"]==2)
        assert np.allclose(out["local"],[2/3,2,2,2,2,2/3])
        results.append(out)
    assert np.allclose(results[0]["global_rate"],results[1]["global_rate"])


def test_two_tip_families_have_no_rate_evidence():
    tree = dendropy.Tree.get(data="[&R] (A:1,B:1);",schema="newick")
    d = opportunities(tree,"AB",np.arange(2),np.array([[0,2],[2,1]]),np.array([[0,2],[2,0]]),
                      np.array([0]),np.array([1]))
    assert d["votes"][0]==0 and d["local"][0]<0 and not d["valid"][0]
