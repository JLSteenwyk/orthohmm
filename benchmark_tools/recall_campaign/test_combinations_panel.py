import numpy as np
import pytest
from combinations_panel import factorial


def test_independent_recovery_arms_and_compatibility():
    g=np.array([0,0,2,3,4])
    a=np.array([0,0,0,3,4])
    b=np.array([0,0,2,3,3])
    h=np.array([3*5+4])
    t=np.array([1])
    variants={name:(lab,p) for name,lab,p in factorial(g,a,b,h,t)}
    assert len(variants)==8 and not len(variants["M1L0T0"][1])
    final,extra=variants["M1L1T1"]
    assert final.tolist()==[0,0,0,3,3] and extra.tolist()==[1,19]
    with pytest.raises(ValueError,match="Overlapping"):
        list(factorial(g,a,a,h,t))
    with pytest.raises(ValueError,match="split"):
        list(factorial(g,np.array([0,2,2,3,4]),b,h,t))
