import numpy as np
import pytest
from relay_groups import novelty


def test_novelty_requires_winning_direction():
    sig = dict(x=np.array([0,2,4]),y=np.array([1,3,5]),reciprocal=np.array([0,1,0],bool))
    h = np.array([0,3,5]),np.array([1,2,4])
    assert novelty(6,h,sig).tolist()==[True,True,False]
    with pytest.raises(ValueError):
        novelty(6,(h[0][::-1],h[1][::-1]),sig)
