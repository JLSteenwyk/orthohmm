import numpy as np
import pytest
from context_cost import schedule,occupancy,sizes


def test_fixed_schedule_skew():
    assert schedule([5,1,2],2)==5
    assert schedule([2,2,1],2)==3
    assert schedule([1,5,6],1)==12
    assert schedule([1,5,6],16)==6
    skew = occupancy([1,8,1,1],[4,0,1,0])
    assert skew["inactive"]==2 and skew["inactive_s"]==9 and skew["slowest_decile_calls"]==0
    assert list(sizes(np.array([2,24,25,26,99,501,1000])))==[25,25,25,50,100,1000,1000]
    with pytest.raises(ValueError):
        schedule([np.nan],8)
    with pytest.raises(ValueError):
        sizes(np.array([4,1001]))
