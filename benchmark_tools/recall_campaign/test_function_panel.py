import numpy as np
import pytest

from function_panel import covered, overlap


def test_distinct_protein_coverage():
    sp = np.array([1,1,0,0,1,2])
    assert covered(sp,np.array([2,3,2*6+5])).tolist()==[2,1,1]
    with pytest.raises(ValueError,match="cross-species"):
        covered(sp,np.array([1]))


def test_conditional_scores_not_interchangeable():
    a = np.array([2,4,5]),np.array([.2,.5,.7])
    b = np.array([4,9,2]),np.array([.5,.5,.1])
    r = overlap(a,b)
    assert r["shared"]==2 and r["changed"]==1
    assert [r["shared_sum"],r["phy_shared_sum"],r["unshared_sum"]]==pytest.approx([.7,.6,.7])
    assert overlap(a,a)["unshared_sum"]==0
