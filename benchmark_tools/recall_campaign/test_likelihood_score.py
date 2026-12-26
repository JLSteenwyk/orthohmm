import numpy as np
import pytest
from likelihood_score import channels


def test_old_new_union_and_veto():
    # Native 0-1 only in A; 0-2 is common; 1-2 and 2-3 in B only.
    z = dict(family=np.zeros(4,dtype=int),control=np.array([1,2]),alternative=np.array([2,6,11]),
             control_high=np.ones(2,bool), alternative_high=np.ones(3,bool))
    c = {k:v.tolist() for k,v in channels(z,np.array([1]))}
    assert c["both_high"]==[2] and c["fasttree_only"]==[]
    assert c["iqtree_only"]==[6,11] and c["either"]==[2,6,11]
    assert c["both_supported"]==[] and c["iqtree_supported"]==[11]
    with pytest.raises(ValueError):
        list(channels(z,np.array([1,1])))
    z["family"][2]=1
    with pytest.raises(ValueError):
        list(channels(z,np.array([1])))
