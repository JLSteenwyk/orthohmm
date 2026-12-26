import numpy as np
import pytest
from flow_shards import assign


def test_shards_cover_whole_parents_once():
    pre=np.array([0,0,0,1,1,2,2])
    x=np.array([0,0,1,3,5])
    y=np.array([1,2,2,4,6])
    graph=x,y,np.ones(len(x))
    result=assign(pre,graph,2)
    assert len(result)==2 and sorted(np.concatenate(result))==list(range(5))
    assert not set(pre[x[result[0]]])&set(pre[x[result[1]]])
    assert len(assign(pre,graph,10))==3
    y[0]=6
    with pytest.raises(ValueError,match="disconnected"):
        assign(pre,graph,2)
