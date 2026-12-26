import numpy as np
import pytest
from disjoint_errors import validate,classify_channels


def test_new_pair_can_be_inside_an_existing_root_but_not_across_old_roots():
    old = [[0,1,2],[3]]
    calls = dict(original=np.array([1,1,1,2]),final=np.ones(4),native=[1],extra=[2,3],
                 external=[3],internal=[2],joins=1)
    count = dict(used_a=1,used_b=1,added=2,joins=1)
    _,output = validate(calls,old,{(0,1)},count)
    assert output==dict(A={(0,3)},B={(0,2)})
    for k in (1,3,7):
        with pytest.raises(ValueError):
            validate(dict(calls,internal=[k],extra=[3,k]),old,{(0,1)},count)


def test_true_different_copy_is_not_an_outgroup():
    origins = {"a":(1,0,1,1),"b":(1,1,1,2),"c":(1,2,1,None)}
    channels = dict(A={(0,1)},B={(0,2)})
    x,y = classify_channels(channels,{(0,2)},"abc",origins)
    assert x["different_track"]==1 and y["outgroup"]==1
    with pytest.raises(ValueError):
        list(classify_channels(channels,set(),"abc",origins))
