import numpy as np
import pytest

from complement_errors import classify,partition


def test_pre_and_post_speciation_errors_are_not_conflated():
    a = (2,1,0,1)
    assert classify(a,(2,3,0,2))==("different_track",False)
    assert classify(a,(2,3,0,None))==("outgroup",True)
    assert classify(a,(2,3,1,1))==("ancient",False)
    assert classify(a,(3,3,0,1))==("between",False)
    with pytest.raises(ValueError):
        classify(a,a)


def test_channel_order_and_coverage():
    z = dict(extra=np.array([2,4]),calibrated=np.array([3,2]),parsimony=np.array([4,6]))
    assert partition(z)["calibrated"].tolist()==[2]
    with pytest.raises(ValueError):
        partition(dict(z,parsimony=np.array([4,2])))
