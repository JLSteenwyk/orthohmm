import numpy as np
import pytest

from lineage_transfer import resolve


def test_direct_priorities():
    sp = np.array([0,0,0,0,0,1],np.int32)
    g = np.arange(len(sp))
    part = dict(keys=np.arange(5)*6+5,a=np.array([False,True,True,False,False]),
                l=np.array([True,False,False,True,True]),rbh=np.ones(5,bool),
                local=np.ones(5),inside=np.zeros(5,bool),gap=np.arange(5.),identity=np.ones(5))
    merged,keys,n,tail = resolve(g,sp,[part])
    assert n==4 and list(keys)==[11,17,23,29] and list(tail)==[23,29]
    assert len(np.unique(merged))==2
    assert resolve(g,sp,[])[2]==0
    with pytest.raises(ValueError):
        resolve(g,sp,[part,part])
