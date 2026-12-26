import numpy as np
import pytest
from event_joint import decisions,variants


def test_priority_and_separate_reconstruction_of_all_combinations():
    indices = np.arange(4)
    z = dict(local=np.array([1.,1.,.6,-1]),old=indices==0,rbh=indices<2,strict=indices==0,
          keys=np.array([1,2,3,7]),inside=indices==2,direct=indices<3,
          global_rate=np.ones(4),votes=np.full(4,3),valid=indices<3)
    rules = {k:a.tolist() for k,a in decisions(z)}
    assert rules["A"]==[0] and rules["D"]==[1,2,3]
    assert rules["joint"]==[0,1,2] and rules["narrow"]==[0,1]
    assert rules["mutual"]==[0,1] and rules["inside"]==[0,2]
    data = {label:extra.tolist() for label,_,extra,_,_ in variants(indices,indices,np.array([],int),z)}
    assert data["band"]==[1,2,3]
    with pytest.raises(ValueError):
        list(variants(indices,indices,np.array([2]),z))
