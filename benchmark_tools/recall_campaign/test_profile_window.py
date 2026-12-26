import numpy as np
from profile_window import margin


def test_rival_from_either_direction_and_tied_first_choices():
    x=np.array([0,0,1,1,2])
    y=np.array([1,2,2,3,3])
    w=np.array([.6,1.,1.,.5,.1])
    active=np.ones(5,bool)
    all_c=margin(4,x,y,w,active)
    np.testing.assert_allclose(all_c,[[-1,-1],[.4,0],[.4,0],[-1,.8],[-1,-1]])
    active[1]=False
    subset=margin(4,x,y,w,active)
    np.testing.assert_allclose(subset,[[1,-1],[-1,-1],[.4,.9],[-1,.8],[-1,-1]])
    assert (margin(4,x,y,0*w,active)==-1).all()
