import numpy as np
import pytest

import functional_sources as src


def test_root_overlap_support_and_independent_samples():
    keys = np.arange(3)
    panels = [(np.array(x),np.array(y)) for x,y in [([0,1],[2,1]),([1],[1]),([0,1,2],[4,2,3])]]
    code,coverage = src.encode(keys,panels,np.array([1,2,0]))
    assert sum(r["submitted"] for r in coverage)==3
    raw = [(np.array(x),np.array(y)) for x,y in [([0,1],[.1,.2]),([1],[.2]),([2,0],[.4,.1])]]
    cells,counts = src.summarize("FAS",keys,code,raw)
    assert sorted(r["mask"] for r in cells)==[3,3,4,5,5]
    assert [r["both"] for r in counts]==[1,1,0] and sum(r["changed"] for r in counts)==0
    assert [r["original"] for r in cells if r["arm"]=="recovery" and r["directions"]==1]==["outside"]
    raw[1] = (np.array([0]),np.array([.1]))
    with pytest.raises(ValueError,match="unsubmitted"):
        src.summarize("GO",keys,code,raw)
    panels[1] = (np.array([0,1]),np.array([2,1]))
    with pytest.raises(ValueError,match="overlapping"):
        src.encode(keys,panels,np.array([0,1,2]))
