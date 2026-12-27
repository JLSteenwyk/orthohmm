import numpy as np
from hierarchy_reach import match


def test_match_handles_empty_and_overflow():
    a = np.array([0,2,3,7,8],np.int64)
    assert not match(a,np.array([],np.int64))[0].any()
    k = np.array([1,2,7])
    hit,i = match(a,k)
    assert hit.tolist()==[False,True,False,True,False]
    np.testing.assert_array_equal(k[i[hit]],a[hit])
