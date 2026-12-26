import numpy as np
import pytest

from giant_capacity import assess
from reference import Reference
from scores import Outcome


def test_eligibility():
    g = np.arange(6)
    pairs = [(0,1),(2,3),(1,4),(1,5)]
    ref = Reference("SwissTrees",[(1,a,b,True,False) for a,b in pairs],g)
    prior = Outcome(ref,pairs=np.array([1]))
    ctx = dict(block=np.zeros(6,int),regime=np.array([3]),intact=np.ones(6,bool))
    new = dict(block=np.array([1,1,0,0,1,1]),regime=np.array([1,2]),
               intact=np.array([1,1,1,1,1,0],bool),raw=np.array([0,1,2,2,3,4]))
    loose,strict = assess(ref,prior,g,ctx,new)
    assert loose["initial"]==3 and loose["available"]==2 and loose["lost"]==1
    assert strict["initial"]==1 and strict["available"]==1
    assert loose["involved"]==2 and strict["involved"]==1
    ctx["intact"][2]=False
    with pytest.raises(ValueError):
        list(assess(ref,prior,g,ctx,new))
