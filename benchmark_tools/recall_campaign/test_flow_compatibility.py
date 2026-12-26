import numpy as np
import pytest
from flow_compatibility import compatible,anchored,merge,variants


def test_partial_and_conflicting_internal_relationship():
    g=np.array([2,2,0,1,4,4])
    old=np.array([1,29])
    a=dict(family=np.array([0,0,0,0,1,1]),roots=np.array([0,0,0,0,4,4]),
           keys=np.array([2,3,15,29]))
    local,full,detail=compatible(g,old,a)
    assert detail["missing"]==1 and detail["split"]==0
    assert local.tolist()==[False,False,True,False]
    assert not full.any()
    a["keys"]=np.array([1,2,3,15,29])
    assert compatible(g,old,a)[1].tolist()==[False,True,True,True,False]
    assert compatible(g,old[:1],a)[2]["new_inside"]==1
    a["roots"][5]=5
    assert compatible(g,old,a)[2]["split"]==1
    a["family"][5]=-1
    with pytest.raises(ValueError,match="Partial"):
        compatible(g,old,a)


def test_dsu_drops_full_oversized_component_only():
    g=np.array([4,4,3,0,1,2,6],np.int32)
    keys=np.array([2,9,17,33],np.int64)
    new,keep,count=merge(g,keys,3)
    assert keep.tolist()==[False,False,False,True]
    assert count==1 and new[4]==new[5] and new[:4].tolist()==g[:4].tolist()
    assert anchored(g,keys).tolist()==[True,True,False,False]
    assert np.array_equal(new,merge(g,keys[::-1],3)[0])


def test_distinct_does_not_use_ineligible_tree_or_duplicate_id():
    g=np.arange(4)
    z=dict(keys=np.array([1,2,3]),high=np.ones((3,3),bool),tree=np.eye(3,dtype=bool),
           votes=np.array([[1,1,2],[4,4,5],[6,7,7]]),margin=np.ones((3,2)),parent=np.ones(3,bool))
    ok=np.ones((3,3),bool)
    ok[0,2]=False
    v=dict(variants(g,z,dict(local=ok)))
    assert v["local_majority_all"].tolist()==[1,2,3]
    assert v["local_distinct_all"].tolist()==[2,3]
    assert v["local_H2_tree"].tolist()==[2]
    assert len(v)==46
