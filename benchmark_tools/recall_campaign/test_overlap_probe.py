import numpy as np
import pytest

from overlap_probe import compare


def batch(pairs):
    return (np.array([q for q,t,s in pairs],np.int32),
            np.array([t for q,t,s in pairs],np.int32),
            np.array([s for q,t,s in pairs],np.float64))


def test_overlap_checks_even_nonwinners_in_both_directions():
    first = batch([(800000,1,2),(800000,2,5),(1,800000,4),(2,1,3)])
    second = batch([(1,800000,4),(800000,1,np.nextafter(2.,3.)),(1,2,3)])
    actual = compare(984137,first,second,block=1)
    assert (actual["same"],actual["different"])==(1,1)
    assert actual["conflicts"]==[[800000,1,2.,np.nextafter(2.,3.)]]


def test_missing_and_multiple_candidates():
    a = batch([(2,1,1.)])
    assert not compare(3,a,batch([]))["same"]
    assert not compare(3,batch([]),a)["different"]
    with pytest.raises(ValueError,match="Repeated"):
        compare(3,a,batch([(0,1,2.),(0,1,2.)]))
