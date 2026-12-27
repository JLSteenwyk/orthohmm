import numpy as np
import pytest

from hierarchy_verify import verify


def test_check_both_event_and_output():
    m = {k:np.array([v]) for k,v in dict(a=0,b=1,size_a=1,size_b=1,affinity=2.,gap=1.,floor=1.).items()}
    m["lineage"] = np.zeros(2,dtype=np.int32)
    old = dict(m,keys=np.array([1]))
    assert verify(m,old)["calls"]==1
    with pytest.raises(ValueError):
        verify(m,dict(old,keys=np.array([2])))
    with pytest.raises(ValueError):
        verify(m,dict(old,affinity=np.array([2.1])))
