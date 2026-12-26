import numpy as np
import pytest
from profile_capacity import attributes,scopes


def test_copies_and_prior_completeness_are_different():
    g=np.repeat(np.arange(3),2)
    sp=np.array([0,1,2,3,3,3])
    lca=np.array([[0,4,6,6,4,6,6],[4,1,6,6,4,6,6],[6,6,2,5,6,5,6],[6,6,5,3,6,5,6],
                  [4,4,6,6,4,6,6],[6,6,5,5,6,5,6],[6,6,6,6,6,6,6]])
    t=attributes(g,sp,lca,np.array([1]))
    assert t["full"].tolist()==[True,False,False]
    take={(s,d,k):m.tolist() for s,d,k,m in scopes(np.array([0,1]),np.array([1,2]),t,lca)}
    assert take["both","sisters","simple"]==[True,False]
    assert take["both","sisters","complete"]==[False,False]
    assert take["one_or_more","overlap","two_copy"]==[False,True]
    with pytest.raises(ValueError,match="Inconsistent"):
        attributes(g,sp,lca,np.array([2]))
