import numpy as np
import pytest
from lineage_errors import closure


def test_stage_attribution_reconstructs_both_steps():
    def check(final=(7,7,7,7),l=(11,)):
        return list(closure([0,0,2,3],final,np.array([2,11]),np.array(l),
                            list("abcd"),[0,1,2,3]))

    (first,g,x),(second,h,y) = check()
    assert (first,second)==("A","L")
    assert x=={("a","c")} and y=={("c","d")}
    assert sorted(map(len,g.values()))==[1,3]
    assert list(map(len,h.values()))==[4]
    with pytest.raises(ValueError):
        check(final=(7,8,7,7))
    with pytest.raises(ValueError):
        check(l=(8,))
