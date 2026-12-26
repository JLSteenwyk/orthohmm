import numpy as np

from gap_effect import channels


def test_masks_include_trimmed_only_and_exclude_prior_calls():
    z = dict(family=np.zeros(5,int),control=np.array([1,2,3]),alternative=np.array([2,3,4]),
             control_high=np.ones(3,bool),alternative_high=np.ones(3,bool))
    pairs = {k:x.tolist() for k,x in channels(z,np.array([1]))}
    assert pairs["both"]==pairs["untrimmed"]==[2,3]
    assert pairs["trimmed_only"]==[4]
    assert not pairs["untrimmed_only"]
    assert not pairs["trimmed_supported"]
