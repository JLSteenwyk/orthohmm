import numpy as np
import pytest
from order_width import universe,support


def test_within_locus_background_includes_both_ancestral_copies():
    data=[dict(origins={"a":0,"b":1,"c":0}),dict(origins={"d":0})]
    index={c:i for i,c in enumerate("abcd")}
    sp=np.array([0,0,1,2])
    assert list(universe(data,index,sp))==[2,6]
    with pytest.raises(ValueError,match="Unmapped"):
        universe(data[:1],index,sp)


def test_detection_is_not_mutual_condition():
    either,both=support(np.array([.001,.1,.01,.01]),np.array([.01,.001,.01,.002]),.01)
    assert list(either)==[True,True,False,True] and not any(both)
