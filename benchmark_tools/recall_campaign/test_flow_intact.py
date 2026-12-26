import numpy as np
from flow_intact import roster


def test_no_partial_sources_or_residual_only_blocks():
    g=np.array([0,0,1,2,2,3,4,5])
    sp=np.arange(8)
    p=np.array([0,0,0,0,4,4,6,6])
    z=np.array([0,1,1,3,3,3,6,6])
    parts=dict(G2=p,H2=z,C2=np.arange(8),shattered=np.ones(8,bool))
    assert roster(parts,g,sp)==[((0,1,2),["G2"]),((3,4,5),["H2"])]
    parts["shattered"][0]=False
    assert roster(parts,g,sp)==[((3,4,5),["H2"])]
