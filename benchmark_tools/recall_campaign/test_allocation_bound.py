import numpy as np
import pytest
import allocation_bound as assign


def test_matching_capacity_uses_partner_species_not_gene_alone():
    sp = np.array([1,0,1,0,2],np.int32)
    pairs = np.array([1,3,4,7])
    assert assign.match(pairs,sp).tolist()==[False,True,True,True]
    with pytest.raises(ValueError):
        assign.match(np.array([2]),sp)
    with pytest.raises(ValueError):
        assign.match(np.array([1,1]),sp)


def test_slots_and_edge_direction():
    sp = np.array([1,0,1,0,2],np.int32)
    g = np.array([0,1,1,2,0],np.int32)
    pre = np.array([0,0,0,0,1],np.int32)
    free = assign.vacant(sp,np.array([1]))
    hits = (np.array([0,1,0,2,2,3,4,1]),np.array([3,2,4,3,3,2,4,4]),np.arange(1,9.))
    keys,values = assign.matrix(sp,pre,g,free,[hits])
    assert keys.tolist()==[4,13]
    assert values.tolist()==[[3.,0.],[5.,6.]]
    assert not assign.vacant(sp,np.array([1]))[0,0]
    assert not assign.vacant(sp,np.array([1]))[1,1]
