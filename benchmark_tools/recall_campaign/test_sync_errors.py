import numpy as np
import pytest
from sync_errors import comparison


def test_overlap_not_same_as_both_have_errors():
    g = np.arange(5)
    arms = dict(relay=np.array([0,0,1,1,2]),sync=np.array([0,0,1,2,2]))
    counts = {k:dict(d_tp=1,d_fp=1) for k in arms}
    rows,stats = comparison(g,g,[0,0,1,2,2],{(0,1)},arms,counts)
    assert len(rows)==2 and stats["shared_tp"]==1
    assert stats["shared_fp"]==0 and stats["within"]==1 and stats["between"]==0
    counts["relay"]["d_fp"]=0
    with pytest.raises(ValueError,match="increment"):
        comparison(g,g,[0,0,1,2,2],{(0,1)},arms,counts)
