import numpy as np
import pytest
from track_occupancy import proposals,truth_mask,evaluate


def test_higher_ranked_other_copy_and_ties():
    sp = np.array([0,1,2,2,2])
    z = dict(tr=np.array([[0],[1],[2]]),keys=np.array([7,8,9]),score=np.array([1.,4.,3.]),
             evalue=np.array([2.,.001,.03]),spaced=np.array([7]),contiguous=np.array([7,8]))
    links = proposals(z,sp,"full")
    goal = np.array([2,8])
    assert truth_mask(links,goal,5).tolist()==[True]
    assert not len(proposals(z,sp,"spaced")[0])
    a = dict(evaluate(z,np.arange(5),sp,np.array([1]),goal))
    assert a["full","any","0.01",False]==dict(total=1,flagged=1,genuine=1)
    assert not a["full","any","0.0001",False]["flagged"]
    assert not a["full","internal","0.01",False]["flagged"]
    z["score"][-1] = 4
    assert not len(proposals(z,sp,"full")[0])
    assert len(proposals(z,sp,"contiguous")[0])==1
    z["keys"][-1] = 12
    with pytest.raises(ValueError):
        proposals(z,sp,"full")
