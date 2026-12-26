import numpy as np
import pytest
from event_diagnostic import bins,concentration


def test_missing_age_and_boundary_semantics():
    assert bins(np.array([-1,0,.5,.51,1.,1.01,1.5,2.,2.1])).tolist()==[-1,0,0,1,1,2,2,3,4]
    with pytest.raises(ValueError):
        bins(np.array([-.1]))
    with pytest.raises(ValueError):
        bins(np.array([np.inf]))


def test_event_count_is_local_to_source():
    z = dict(event=np.array([1,1,1]),source=np.array([0,1,0]))
    assert concentration(z,np.arange(3))==(2,2)
    assert concentration(z,np.array([],int))==(0,0)
