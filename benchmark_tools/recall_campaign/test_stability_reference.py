import numpy as np
import pytest
from hashlib import sha256

from stability_reference import reversed_values,slices


def test_rows_and_columns_reversed_independently():
    p = [np.array([[0,1,-1],[-1,3,5]]),np.array([[4],[6]])]
    data = [np.array([1,2,3,4]),np.array([5,6])]
    assert reversed_values(p,data,3).tolist()==[6,4,3,5,2]
    with pytest.raises(ValueError):
        reversed_values(p,data,5)
    with pytest.raises(ValueError):
        reversed_values(p,data[::-1],3)


def test_slice_checks_plan_and_coverage():
    arr = np.array([5,3,4,7,9],np.int32)
    plan = [dict(step=0,count=2,start=0,raw=sha256(arr[:2]).hexdigest()),
            dict(step=1,count=3,start=2,raw=sha256(arr[2:]).hexdigest())]
    assert list(slices(dict(raw=arr),plan))==plan
    for rejected in (plan[:-1],plan[::-1],plan[:1]+[dict(plan[1],raw="bad")]):
        with pytest.raises(ValueError):
            list(slices(dict(raw=arr),rejected))
