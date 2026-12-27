import numpy as np
import pytest

import simulate_coalescence as sim


@pytest.mark.parametrize("style,count", [("either",1),("mutual",0)])
def test_policy(style,count):
    hits = (np.array([0,1,2]),np.array([1,2,1]),np.array([2.,1.,.5]))
    g = np.array([0,0,1],np.int32)
    sp = np.array([0,0,1],np.int32)
    rule = f"drop.source.taxon.{style}.covered"
    result,n,k = sim.project(rule,g,sp,np.array([0,0]),hits)
    assert n==1 and k==count
    assert np.array_equal(result,g*(1-count))
    with pytest.raises(ValueError):
        sim.project(rule+".bogus",g,sp,np.array([0,0]),hits)
