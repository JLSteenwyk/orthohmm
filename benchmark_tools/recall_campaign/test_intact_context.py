import numpy as np
import pytest
from intact_context import select


def test_only_full_partial_groups_qualified():
    original = np.repeat([0,2,5,6,8],[3,4,2,2,5])
    can = np.arange(len(original))
    can[0:2] = 0
    can[4:6] = 4
    can[-2:] = len(original)-1
    sp = np.arange(len(original))%3
    sp[9:11] = 0
    parts,notes = select(original,can,sp,4)
    assert parts==[[3,4,5,6]]
    assert [v["disposition"] for v in notes]==["admitted","unchanged","mono","over_limit"]
    assert notes[0]["context"]==notes[0]["isolated"]==2
    with pytest.raises(ValueError):
        select(original,can,sp[1:])
