import numpy as np
import pytest

import relay_audit as a


def test_distinguish_nomination_from_target_calibrated_significance():
    t = dict(x=np.array([0,0,1,2]),y=np.array([1,2,0,0]),
             lengths=np.array([9,16,25]),raw=np.array([12,15,24,15]),
             evalue=np.array([.0001,.1,.00001,.2]),found=-np.ones(4))
    e = dict(keys=np.array([1,3]),undirected=np.array([1]),
             ranks=np.array([[1,2]]),score=np.array([1.,2.]),evalue=t["evalue"][[0,2]])
    out = a.oriented(3,t,e)
    for k,v in out.items():
        assert v.tolist()==[k!="two_pass",False]
    e["evalue"][0] = 0.
    with pytest.raises(ValueError,match="Changed HMM"):
        a.oriented(3,t,e)


def test_reject_orphan():
    t = dict(x=np.array([0,1]),y=np.array([1,0]),
             lengths=np.array([9,16]),raw=np.array([12,24]),
             evalue=np.array([.0001,.1]),found=-np.ones(2))
    e = dict(keys=np.array([1]),score=np.array([1.]),evalue=np.array([.0001]))
    with pytest.raises(ValueError,match="Unpaired"):
        a.oriented(2,t,e)
