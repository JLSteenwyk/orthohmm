import numpy as np
import pytest
from retained_resolution import project,check_alternative


def test_only_unchanged_roots_and_exact_confidence():
    root = np.array([5,7,5,5])
    k,b = project(np.array([1,2,3,7,11]),np.array([1,7,3,0,0]),root)
    assert k.tolist()==[2,3,11]
    ref = dict(keys=k,codes=np.array([1,2,3]))
    check_alternative(dict(keys=k,unchanged=b),ref,root)
    with pytest.raises(ValueError):
        check_alternative(dict(keys=k,unchanged=b[::-1]),ref,root)
