import dendropy
import numpy as np
import pytest

from event_augmented import model,compute,assemble,verify


def test_overlapping_ancient_children_not_used_for_local_clock():
    tree = dendropy.Tree.get(data="[&R] ((A:1,B:1):4,(C:1,D:1):4);",schema="newick")
    path = np.array([[0,2],[2,0]])
    guide = np.array([[0,2,2],[2,1,2],[2,2,2]])
    sp = np.array([0,1,0,1])
    base,new = np.array([1,11]),np.array([3,6])
    before = model.opportunities(tree,"ABCD",sp,guide,path,*divmod(base,4))
    data = compute(tree,np.arange(4),"ABCD",sp,guide,path,base,new)
    verify(data,dict(keys=base,**before),new)
    assert data["local"].tolist()==[1.,5.,5.,1.]
    assert data["strict"].tolist()==[True,False,False,True]
    assert data["votes"].tolist()==[1,2,2,1]
    with pytest.raises(ValueError):
        assemble([data,data])
    with pytest.raises(ValueError):
        compute(tree,np.arange(4),"ABCD",sp,guide,path,base,base)
