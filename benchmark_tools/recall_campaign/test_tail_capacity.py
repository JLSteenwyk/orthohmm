import numpy as np
import pytest

from tail_capacity import tail,register


def test_all_or_nothing():
    mode = np.array([0,0,0,0,4,5])
    active = np.ones(6,bool)
    sp = np.array([0,1,0,2,2,0])
    g = np.array([0,1,2,3,3,5])
    assert tail(mode,active,g,sp,2,3)==[(0,1,2)]
    assert tail(mode,active,g,sp,3,6)==[]
    assert tail(mode,active,g,sp,0,2)==[]


def test_summary():
    seq = np.arange(1,5)
    record = [((0,1),("a","b")),((1,3),("b",))]
    assigned,stats = register(record,"a",4,seq)
    assert list(assigned)==[0,0,-1,-1]
    assert stats["residues"]==3 and stats["work"]==6
    with pytest.raises(ValueError,match="Overlapping"):
        register(record,"b",4,seq)
