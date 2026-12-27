import numpy as np
import pytest

import both_searches as s


def test_directed_hits_remove_repeats_not_the_reverse():
    n = 984137
    a,b,c = 130000,180000,980000
    first = np.array([a*n+b])
    full = [np.array(x) for x in ((a,b,b,c),(b,a,c,b),(1.,2.,3.,4.))]
    novel = [v[[3,2,1]] for v in full]
    old = s.verify_subset(n,first,full,novel)
    calls = np.array([a*n+b,b*n+c,a*n+c])
    assert s.direct(calls,first,n).tolist()==[1,0,0]
    assert s.direct(calls,old,n).tolist()==[1,2,0]
    novel[2][0] += 1e-9
    with pytest.raises(ValueError,match="score"):
        s.verify_subset(n,first,full,novel)
    assert s.cell(3*9+1)==dict(source="hmm_complement",primary=0,novel=1)
    with pytest.raises(ValueError,match="direction"):
        s.cell(3*9+5)
