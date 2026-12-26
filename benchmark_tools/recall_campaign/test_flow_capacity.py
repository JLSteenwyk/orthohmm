import numpy as np
from flow_capacity import scopes


def test_components_that_span_boundaries_are_not_intact():
    pre=np.array([0,0,0,1,1,2])
    can=np.arange(6)
    can[0]=1
    active=np.array([0,0,1,1,1,0],bool)
    d=scopes(pre,can,active,np.array([0,1,2,2,4,5]))
    assert np.flatnonzero(d["intact"]).tolist()==[4]
    assert np.flatnonzero(d["single"]).tolist()==[4]
    assert np.flatnonzero(d["all"]).tolist()==[2,3,4]
