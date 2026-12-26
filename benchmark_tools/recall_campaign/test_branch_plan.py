import numpy as np

from branch_ceiling import local
from branch_plan import allowed,vote
from test_branch_ceiling import example


def test_branch_plan_separates_membership_from_outside_orthology():
    g,sp,info,lca = example()
    hits = np.array([0,3,0,3,2,6]),np.array([3,0,3,0,1,0]),np.array([5.,4.,5.,4.,2.,3.])
    link = local(g,sp,info,lca,hits)
    code = vote(g,link,hits)
    assert code.tolist()==[1]
    x,y = np.array([2,3,0,6]),np.array([3,2,4,0])
    assert allowed(g,sp,info,lca,code,x,y,True).tolist()==[True,True,False,False]
    assert allowed(g,sp,info,lca,code,x,y,False).tolist()==[True,True,True,False]


def test_branch_plan_empty_ok():
    g,sp,info,lca = example()
    hits = np.array([0,0]),np.array([3,0]),np.array([.5,2.])
    assert not vote(g,local(g,sp,info,lca,hits),hits).size
