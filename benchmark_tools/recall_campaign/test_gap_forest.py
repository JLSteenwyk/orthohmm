import numpy as np
import pytest

from gap_forest import verify_record


def test_rejects_extra_repeated_changes_and_crossings():
    roots = np.arange(8)
    roots[4] = 1
    control = np.array([25])
    old = (np.array([1,1,6]),control)
    verify_record([1,4,6],control,old,old,roots,8)
    for wrong in (np.array([25,25]),np.array([27]),np.array([29])):
        with pytest.raises(ValueError):
            verify_record([1,4,6],control,(old[0],wrong),old,roots,8)
    with pytest.raises(ValueError):
        verify_record([1,4,6],control-1,old,old,roots,8)
