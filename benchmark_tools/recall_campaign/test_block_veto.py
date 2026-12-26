import numpy as np
from block_veto import competition


def test_outside_assignment_and_clear_competing_hit_are_different():
    # Gene 0 is placed against two copies from species 1. Its strongest
    # match belongs to the species but lies outside the proposed subtree.
    sp=np.array([0,1,1,1,2])
    g=np.array([0,1,2,0,4])
    keys=np.array([1,2,4])
    idx=np.array([0,0,1])
    hits=(np.array([0,0,0,1,4]),np.array([1,2,3,0,0]),np.array([1.,2.,3.,2.,2.]))
    c=competition(sp,g,2,keys,idx,hits)
    assert c["cells"].tolist()==[3,2]
    assert c["external"].tolist()==[1,0]
    assert c["conflict"].tolist()==[1,0] and c["occupied"].tolist()==[1,1]
    hits[2][2]=2.01
    c=competition(sp,g,2,keys,idx,hits)
    assert not c["conflict"].any()
    assert c["contested"].tolist()==[1,0] and c["external"].tolist()==[1,0]
