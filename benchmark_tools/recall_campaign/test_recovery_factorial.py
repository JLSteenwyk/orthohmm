import numpy as np
import pytest
import recovery_factorial as f


def test_interventions_are_separable():
    start=np.array([1,1,2,2,5,6,7])
    merged=np.array([1,1,1,1,5,5,7])
    island=np.array([0,0,0,0,1,1,0],bool)
    grid={(a,b):g.tolist() for a,b,g in f.separate(start,merged,island)}
    assert grid[0,0]==start.tolist() and grid[1,1]==merged.tolist()
    assert grid[0,1]==[1,1,2,2,5,5,7] and grid[1,0]==[1,1,1,1,5,6,7]
    assert f.signature(start.astype(np.int32))==f.signature(start)
    assert len(list(f.separate(start,start,np.zeros(7,bool))))==4


def test_interventions_reject_collisions():
    with pytest.raises(ValueError):
        list(f.separate(np.arange(3),np.zeros(3,int),np.array([1,1,0],bool)))
    with pytest.raises(ValueError):
        list(f.separate(np.arange(4),np.array([2,2,1,1]),np.array([1,1,0,0],bool)))
    with pytest.raises(ValueError):
        list(f.separate(np.arange(3),np.arange(3),np.array([1,1,0],bool)))
