import numpy as np
import pytest

from profile_rivals import margins,accept,occurrences


@pytest.mark.parametrize("rival,first",[(.7,-.4),(.5,0),(.45,.1)])
def test_profile_rivals_by_taxon_and_block(rival,first):
    g = np.array([0,2,2,3,3,5])
    sp = np.array([0,1,2,1,3,4])
    x,y = np.array([0,0,0]),np.array([2,3,5])
    # The best global competitor does not contain either target species.
    meta = dict(x=x,y=y,key=y,raw_normalized=np.array([.5,rival,1.]),all_raw=-np.ones(3))
    look = occurrences(g,sp,x,y)
    _,gap = margins(g,sp,meta,look,"raw",np.array([1,2]))
    assert np.allclose(gap,[first,1.])
    edges = np.array([0,0])
    prior = np.array([True])
    assert accept(edges,gap,prior,0,True).tolist()==[first>0,first>0]
    assert accept(edges,gap,prior,0,False).tolist()==[first>0,True]
    assert not accept(edges,gap,np.array([False]),0,False).any()


def test_profile_rivals_block_margin_boundary():
    edge = np.array([0,0,1,1])
    gap = np.array([.1,.05,.1,.5])
    assert accept(edge,gap,np.ones(2,bool),.1,True).tolist()==[False,False,True,True]
