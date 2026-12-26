import numpy as np
import pytest
from terminal_limits import limits


def test_capacity_can_come_from_a_different_representative():
    g = np.array([0,0,1,1,2])
    sp = np.array([0,1,2,3,0])
    lengths = np.array([95,50,100,100,80])
    keep = np.array([1])
    absent = np.empty(0,np.int64)
    args = (np.array([2,9,14]),g,sp,lengths,np.array([1]),np.array([100]))
    result = limits(*args,np.array([0,1,4]),keep,keep,absent)
    assert (result["disjoint"],result["unequal_length"],result["nominated"])==(2,2,1)
    nohit = limits(*args,np.array([0]),absent,absent,absent)
    assert nohit["representative"]==1 and nohit["unequal_length"]==0
    with pytest.raises(ValueError,match="outside opportunity"):
        limits(*args,np.array([0]),keep,absent,absent)
