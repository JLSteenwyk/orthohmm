import numpy as np
import pytest

import relay_capacity as rc


def test_paths():
    x = np.array([0,1,2,2,3,3,4,4,5])
    y = np.array([1,0,0,1,0,1,0,1,0])
    sp = np.array([0,1,0,2,2,3])
    a = rc.graph(x,y,np.arange(1,10,dtype=float),6)
    assert a[0,1]==2 and a[1,0]==2
    results = rc.paths(np.array([0,1,1]),np.array([1,0,5]),sp,a.indptr,a.indices,a.data)
    assert results[0].tolist()==[[3,2,1],[3,2,1],[1,1,1]]
    assert list(results[1])==[7,7,2]
    with pytest.raises(ValueError):
        rc.graph(np.r_[x,0],np.r_[y,1],np.ones(10),6)


def test_opportunity():
    evidence = {k:np.zeros(6,bool) for k in ("targeted","spaced","global4")}
    evidence["spaced"][0] = True
    evidence["targeted"][5] = True
    t = dict(found=np.zeros(6),evalue=np.zeros(6),rank=np.full(6,111))
    p = rc.collapse(t,evidence,np.arange(3),3)
    assert list(p["after_prior"])==[True,True,False] and list(p["after_all"])==[False,True,False]
