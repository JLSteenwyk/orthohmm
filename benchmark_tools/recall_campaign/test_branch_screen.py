"""No pair of duplicated copies becomes an orthology call by membership alone."""
import numpy as np

from branch_ceiling import local
from branch_screen import anchored,policies,independent
from test_branch_ceiling import example


def inputs(out=1.):
    g,sp,meta,lca = example()
    hits = np.array([0,3,0,3]),np.array([3,0,2,2]),np.array([5.,4.,2.,out])
    link = local(g,sp,meta,lca,hits)
    d = anchored(g,sp,lca,meta,np.array([1,2]),hits,link,np.ones(len(g)),np.zeros(4,bool))
    return g,sp,d


def test_branch_screen_no_duplicate_call_or_ingroup_lift():
    g,sp,d = inputs()
    assert d["top"].tolist()==[2] and d["margin"].tolist()==[.6]
    for label,new,keys,joins,_ in policies(g,sp,d):
        if label.endswith("twochildren"):
            assert not joins and not len(keys)
        else:
            assert joins==1 and new[0]==new[3]
            assert keys.tolist()==[2*len(g)+3]


def test_branch_screen_observed_outgroup_contradiction():
    g,sp,d = inputs(4.)
    assert not d["x"].size
    assert all(not len(k) for _,_,k,_,_ in policies(g,sp,d))


def test_branch_screen_disjoint_whole_components():
    g = np.array([1,7,13])
    assert independent(5,g,np.array([1,2,0])).tolist()==[False,True,False]
    assert independent(5,g,np.array([0,2,1])).tolist()==[True,False,True]
