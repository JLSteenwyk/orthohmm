import numpy as np
import pytest

from relay_replay import choose


def test_require_reciprocal_nomination_and_scores():
    e = dict(keys=np.array([1,2,3,5,6,7]),undirected=np.array([1,2,5]),
             ranks=np.array([[1,1],[3,0],[4,7]]),
             evalue=np.array([.0001,0.,.00001,0.,.00001,0.]))
    assert choose(e,3,"full").tolist()==[False,True,True,True,True,True]
    assert choose(e,3,"mutual").tolist()==[False,False,False,True,False,True]
    with pytest.raises(ValueError):
        choose(e,3,"one")
    e["keys"][-1] = 6
    with pytest.raises(ValueError):
        choose(e,3,"full")
