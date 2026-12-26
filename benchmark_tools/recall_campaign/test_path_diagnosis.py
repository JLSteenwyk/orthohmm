from collections import defaultdict
import numpy as np
from path_diagnosis import bins,chosen


def test_mixed_bridge_correct_competing_copy():
    # 0 in A; 1,2,3 in B. 0--1 correct, 0--2 incorrect; no 0--3 relationship.
    sp = np.array([0,1,1,1])
    g = np.array([0,1,1,2])
    h = defaultdict(set,{0:{1},2:{1}})
    changes = bins(np.array([1,2]),np.array([1]),sp,np.arange(4),g,h,
                   {1:(True,"none"),2:(False,"one_sided_loss")})
    assert sum(changes.values())==2
    wrong, = [k for k in changes if not k[0]]
    assert wrong[1:6]==("one_sided_loss","absent+inside",1,1,1)
    assert wrong[-2:]==("mixed",1)
    assert chosen("winner_0.75_any:signal:direct:genes")
    assert not chosen("winner_0.75_any:signal:direct:any")
