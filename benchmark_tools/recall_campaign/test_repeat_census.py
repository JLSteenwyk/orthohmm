import numpy as np
import pytest

from orthohmm.recovery_evidence import leaders
from repeat_census import overlap, ranked_classes, classify


def inputs():
    sp = np.asarray([0,0,0,0,0,1,1,1],np.int32)
    x = np.repeat(np.arange(5),3)
    t = np.tile([6,7,5],5)
    t[-1] = 2
    s = np.asarray([3,4,5, 4,3,4, 4,2,3, 5,3,2, 3,2,1],float)
    extra = (np.arange(5),np.full(5,5),np.array([5,4,3,2,1],float))
    return sp,(x,t,s),extra


@pytest.mark.parametrize("batch",[1,4,16])
def test_positions(batch):
    sp,hits,added = inputs()
    expected = [True]*4+[False]
    repeats = overlap(sp,hits,added,batch)
    assert repeats.tolist()==expected
    result = leaders(sp,hits,added)
    kinds = ranked_classes(sp,added,repeats,result)
    assert kinds.tolist()==["winner","tied","runner_up","lower","novel"]
    observations = [dict(query=1,target=5,reference=4,significant=1,conflict=1),
                    dict(query=4,target=5,reference=1,significant=1,conflict=0),
                    dict(query=1,target=2,reference=1,significant=0,conflict=0)]
    assert classify(added,kinds,observations)=={"tied":1,"novel":1}
    with pytest.raises(ValueError):
        classify(added,kinds,[observations[0]]+observations)
    with pytest.raises(ValueError):
        classify(added,kinds,[dict(observations[0],conflict=0)])
    with pytest.raises(ValueError):
        classify(added,kinds,[dict(observations[0],query=100)])


def test_counterexamples():
    sp,hits,added = inputs()
    with pytest.raises(ValueError):
        overlap(sp,tuple(np.r_[v,v] for v in hits),added)
    with pytest.raises(ValueError):
        overlap(sp,hits,tuple(np.r_[v,v] for v in added))
    added[2][3] = 1.5
    with pytest.raises(ValueError):
        overlap(sp,hits,added)
    r = leaders(sp,hits)
    r.runner_up[:] = 0
    with pytest.raises(ValueError):
        ranked_classes(sp,added,np.array([1,1,1,1,0],bool),r)
