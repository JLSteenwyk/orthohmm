import numpy as np
import pytest

from giant_screen import single


def test_conditions():
    axis = np.array([0,1,1])
    sizes = dict(large=axis==2,small=axis==1,combined=axis>0)
    masks = [sizes,{"pass":np.array([1,0,1])}]
    x,y,out = single(axis,(1,3,masks))
    assert (x,y)==(1,3) and list(out[0])==["forest"] and out[1] is masks[1]
    assert set(sizes)=={"large","small","combined"}
    with pytest.raises(ValueError):
        single(axis+1,(1,3,masks))
    sizes["small"][0] = True
    with pytest.raises(ValueError):
        single(axis,(1,3,masks))
