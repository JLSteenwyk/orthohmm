import numpy as np
import pytest

import insertion_screen as sc


@pytest.mark.parametrize("direct",[True,False])
def test_limit(direct):
    method = sc.select if direct else sc.select.py_func
    x = np.array([0,2,1,4,6])
    y = np.array([2,4,3,7,5])
    g = np.array([0,0,1,1,2,2,3,3])
    ranked = np.arange(5)
    assert list(method(x,y,g,ranked,3))==[False]*5
    assert list(method(x,y,g,ranked,4))==[True,False,True,True,True]


def test_order_and_direction():
    data = dict(host=np.array([0,1,1,2]),guest=np.array([1,0,2,3]),
                highest=np.array([2,1,2,0]),lowest=np.array([2,0,1,0]),
                count=np.array([1,2,1,6]),total=np.array([2,2,2,6]),
                retains=np.array([True,False,True,True]))
    assert list(sc.order(data,4,"unrestricted",False,True))==[]
    assert list(sc.order(data,4,"unrestricted",False,False))==[3,1,2]
    assert list(sc.order(data,4,"one",True,False))==[0,2]
    assert list(sc.order(data,4,"every",False,False))==[0,2]
    assert list(sc.order(data,4,"reciprocal",False,True))==[0]


def test_whole_union_readback():
    g = np.array([0,0,0,1,1],np.int32)
    keys = np.array([1,7,19])
    sp = np.arange(5,dtype=np.int32)
    t = sc.io.Atoms(g,keys,sp)
    data,_ = sc.io.proposals(t,np.array([8,9]))
    data.update(lowest=np.array([2]),highest=np.array([2]))
    out,added,info = sc.evaluate(data,g,sp,keys,"every",False,True)
    assert list(added)==[8,9] and len(np.unique(out))==1
    assert info["checked"]==info["partial"]==1
    data.update(keys=np.array([3,4]))
    with pytest.raises(ValueError):
        sc.evaluate(data,g,sp,keys,"every",False,True)
