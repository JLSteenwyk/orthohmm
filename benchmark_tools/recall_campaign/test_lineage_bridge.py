import numpy as np
from lineage_bridge import called, check_side, policies, projection


def test_distinguish_ingroup_from_outgroup():
    # ((A,B),C), two copies in A and one gene each in B and C.
    lca=np.array([[0,3,4,3,4],[3,1,4,3,4],[4,4,2,4,4],[3,3,4,3,4],[4,4,4,4,4]])
    sp=np.array([0,0,1,2])
    anchors=np.array([1,0,1,1],bool)
    args=lca,sp,np.array([0,1,3,2]),np.array([0,3,4]),anchors
    both=np.array([3,7])
    assert called(3,0,4,both)
    # B lies within the A/C ancestor, so an A/C non-call creates conflict.
    assert check_side(0,1,both,*args)==(2,1,0,0,1,0)
    assert check_side(0,1,np.array([7]),*args)==(2,0,0,1,2,0)
    assert check_side(0,1,np.array([3]),*args)==(2,1,1,1,2,0)


def test_independent_anchor_copy_veto_and_subset():
    g=np.array([0,0,1,2,2,3])
    f=dict(a=np.array([0,2]),b=np.array([1,3]),n=np.array([2,2]),
           dup_sources=np.array([1,1]),sister=np.array([1,1]),hidden=np.array([0,1]),
           absent=np.zeros(2),unanchored=np.zeros(2),conflict=np.zeros(2))
    a,b,n=projection(g,f,policies(f)["coherent"])
    assert a.tolist()==[0,0,0,2,2,3] and b.sum()==3 and n==2
