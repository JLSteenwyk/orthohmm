import numpy as np
import pytest

from stability_events import compare


def test_handoff_shape():
    valid = np.array([[True,True,False],[False,True,True]])
    fine = np.array([[1.e-6,1.e-4,0.],[0.,.3,.4]])
    old = np.arange(6.).reshape(2,3)
    other = old.copy()
    other[0,:] = -1
    r = compare(old,other,valid,fine)
    assert (r["entries"],r["scored"],r["significant"],r["queries"])==(3,2,1,1)
    r = compare(old[valid],other[valid],valid,fine)
    assert (r["entries"],r["scored"],r["significant"],r["queries"])==(2,2,1,1)
    with pytest.raises(ValueError):
        compare(old,old,valid,fine)
    with pytest.raises(ValueError):
        compare(old,other.ravel(),valid,fine)
