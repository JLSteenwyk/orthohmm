import numpy as np

from copy_availability import assess


def test_nearby_group():
    sp = np.array([0,1,0,1,2])
    primary = np.arange(5)
    g = np.array([0,0,2,2,2])
    hits = [{4},set(),set(),set(),{0}]
    z = assess(sp,g,primary,np.array([1]),[{} for _ in sp],hits,np.array([3,7]))
    assert z[False,"family_direct"]["truth_both"]==1
    assert z[False,"family_direct"]["shared_group"]==1
    assert z[False,"incident"]["truth_any"]==0
    assert z[False,"family_leader"]["truth_any"]==0
