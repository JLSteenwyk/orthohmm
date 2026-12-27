import numpy as np
import pytest

import insertion_capacity as ic


def test_coverage():
    t = ic.io.Atoms(np.array([0,0,1,1,1]),np.array([1,13]),np.arange(5))
    extra = np.array([2,3,7,8,19])
    data,_ = ic.io.proposals(t, extra)
    ic.validate(t,data,extra)
    assert list(ic.allowed(data,"rectangular"))==[2,3,7,8]
    assert list(ic.allowed(data,"partial"))==[19]
    assert list(ic.allowed(data,"all"))==list(extra)
    data["keys"][0]=data["keys"][1]
    with pytest.raises(ValueError):
        ic.validate(t,data,extra)


def test_gate():
    records = [dict(channel=c,endpoint=e,max_gain=0,kind="all")
            for e in ic.ENDPOINTS for c in ic.io.CHANNELS]
    assert not ic.possible(records)
    records[3]["max_gain"]=.01
    assert ic.possible(records)
    with pytest.raises(ValueError):
        ic.possible(records[:-1])
