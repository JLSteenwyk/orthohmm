import numpy as np
import pytest
import trace_conflicts as t


def test_raw_inversion_no_partial_agreement():
    a = np.array([32,30],np.int32)
    b = np.array([20,10],np.int32)
    raw = np.array([0,177],np.int32)
    norm = raw/np.sqrt(a.astype(float)*b)
    assert np.array_equal(t.integers(norm,a,b),raw)
    with pytest.raises(ValueError):
        t.integers(norm+.001,a,b)


def test_join_preserves_direction():
    primary = tuple(map(np.asarray,([0,3,2,0],[1,2,3,3],[1.,2.,3.,4.])))
    changed = tuple(map(np.asarray,([3,2,1],[2,3,0],[2.,2.,1.])))
    assert t.join(4,primary,changed)==(1,{(2,3):(3.,2.)})
