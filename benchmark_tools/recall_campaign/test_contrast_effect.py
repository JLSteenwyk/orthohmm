import numpy as np
import pytest
from contrast_effect import support


def test_absence_or_partial_measurement_is_not_positive():
    a = np.array([[0,0,0,50,0,0],[1,0,38,50,0,0],[2,1,10,50,5,5],
                  [2,2,50,50,-1,3],[4,4,50,50,-4,-3]])
    masks = dict(support(a))
    assert masks["either2"].tolist()==[False,False,False,True,False]
    assert not masks["direct0"].any()
    assert masks["opposed"].tolist()==[False]*4+[True]
    assert sum(masks[k].astype(int) for k in ("absent","missing","partial","complete")).tolist()==[1]*5
    with pytest.raises(ValueError):
        list(support(np.array([[1,3,20,50,-1,1]])))
