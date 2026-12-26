import numpy as np

from mosaic_capacity import opportunities


def test_directed_upper_bound():
    g = np.array([0,0,1,2,3])
    x = np.array([1,2,3,4,3,1])
    y = np.array([2,1,1,1,4,0])
    active = np.array([1,0,1,0,0],bool)
    edges = np.array([1,3*5,2*5+1],np.int64)
    result = opportunities(g,x,y,active,np.sort(edges))
    assert result["anywhere"].tolist()==[True,True,True,True,True,False]
    assert result["observed"].tolist()==[True,True,False,False,False,False]
