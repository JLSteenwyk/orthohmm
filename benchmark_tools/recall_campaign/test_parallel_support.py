from types import SimpleNamespace
import numpy as np
from parallel_support import repeated, triangles, opportunity


def test_matched_two_copy_lineages_across_three_taxa():
    # A1/B1/C1 + A2/B2/C2. The D bridge lacks a parallel match.
    sp=np.array([0,0,1,1,2,2,3])
    g=np.zeros(7,np.int32)
    x=np.array([0,0,2,1,1,3,4],np.int32)
    y=np.array([2,4,4,3,5,5,6],np.int32)
    assert repeated(g,sp,x,y).tolist()==[True]*6+[False]
    assert triangles(len(g),x,y).tolist()==[1]*6+[0]
    assert not len(triangles(len(g),x[:0],y[:0]))


def test_upper_bound_excludes_parent_with_unavoidable_loss():
    g=np.array([0,0,0,1,1,1])
    f=np.array([True,True,False]*2)
    x=np.array([0,3])
    y=np.array([1,5])
    a=np.array([0,0,3,3])
    b=np.array([1,2,4,5])
    data=opportunity(SimpleNamespace(name="test"),g,np.arange(6),np.ones(2,bool),f,(x,y,a,b))
    assert data["certain_lost_tp"]==1 and data["certain_removed_fp"]==2
    assert data["ambiguous_fp"]==2 and data["optimistic_zero_tp_loss_fp"]==2
