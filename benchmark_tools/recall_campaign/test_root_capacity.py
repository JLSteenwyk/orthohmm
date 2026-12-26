import numpy as np
import pytest
from reference import Reference
from scores import Outcome
from root_capacity import assess,joint


def test_bound_vs_actual_calls_within_and_between_roots():
    g=np.array([0,0,2,2,4])
    sp=np.array([0,1,1,2,0])
    r=Reference("SwissTrees",[(0,0,1,1,0),(0,0,2,1,0),(0,0,3,0,0),
                              (0,2,3,1,0),(0,1,2,1,0)],sp)
    old=Outcome(r,pairs=np.array([1]))
    z=np.array([2])
    p=dict(x=np.array([0]),y=z,size_x=z,size_y=z,overlap=z>0,distinct=z>0,
           votes_x=z,votes_y=z,win_x=z>0,win_y=z>0,D=z>0,S=z<0)
    details=list(assess(r,g,old,p))
    assert len(details)==12 and details[0]["available"]==1
    assert details[0]["added_fp"]==1 and details[0]["removed_fp"]==0
    assert details[0]["added_tp"]==1 and details[0]["lost_tp"]==0
    assert details[0]["max_f1"]>details[0]["f1"]
    assert details[3]["available"]==0
    assert details[-1]["available"]==1 and "added_fp" not in details[-1]
    with pytest.raises(ValueError):
        joint(g,np.array([0,0]),np.array([2,4]))
