"""Neither shared membership nor in-clade orthology is an outgroup witness."""
import numpy as np

from branch_audit import links,projections
from test_branch_ceiling import example


def trial(calls):
    g,sp,info,lca = example()
    arm = dict(family=np.array([0,0,0,0,0,-1,-1,-1]),roots=np.array([0,0,0,0,0,5,6,7]),
               keys=np.array(calls),tree=np.ones(len(calls),bool),high=np.ones(len(calls),bool))
    support,index,keys,row = links(g,sp,np.array([2]),lca,np.array([1]),arm)
    return {k:extra.tolist() for k,new,extra,joins,clock in projections(g,support,index,keys)}


def test_branch_audit_requires_native_and_no_lost_pairs():
    assert all(not extra for extra in trial([19]).values())
    assert all(not extra for extra in trial([2,4]).values())
    assert all(extra==[19] for extra in trial([2,19]).values())


def test_branch_audit_clean_and_exact_vetoes():
    assert trial([2,4,19])["intact_open_all"]==[19]
    assert trial([2,4,19])["intact_clean_all"]==[]
    assert trial([1,2,19])["intact_clean_all"]==[19]
    assert trial([1,2,19])["exact_clean_all"]==[]
