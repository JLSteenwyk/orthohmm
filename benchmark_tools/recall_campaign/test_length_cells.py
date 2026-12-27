import numpy as np
import pytest

from length_cells import compress,types


def test_boundaries_independent():
    a,b = np.array([150,149,149,200]),np.array([301,298,299,150])
    same = np.array([True,False,False,True])
    found = np.array([False,True,False,True])
    assert types(a,b,found,same).tolist()==[11,4,7,8]
    assert types(b,a,found,same).tolist()==[11,4,7,8]
    with pytest.raises(ValueError):
        types(a*0,b,found,same)


def test_cube_preserves_asymmetry():
    units = np.array([0,0,0,0,2])
    x,y = np.array([1,1,0,0,1],bool),np.array([1,0,1,0,0],bool)
    a,b = list(compress(units,units,np.array([0,0,0,0,13]),x,y))
    assert (a["both"],a["oh_only"],a["of_only"],a["neither"])==(1,1,1,1)
    assert b["index"]==2 and b["oh_only"]==1 and b["of_only"]==0
    assert (b["within"],b["short"],b["unequal"],b["indirect"])==(1,1,0,1)
    with pytest.raises(ValueError):
        list(compress(units,units-1,units,x,y))
