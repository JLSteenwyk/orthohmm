import numpy as np
from event_score import rank,hypotheses


def test_local_bands_require_support_and_handle_missing_data():
    a = np.array([1.,.25,1.5,-1.,1.,0.,2.])
    z = dict(keys=np.arange(len(a)),local=a,valid=a>=0,strict=np.arange(len(a))!=1,
             votes=np.array([2,3,5,0,4,4,4]),global_rate=a,split=a,
             inside=np.arange(len(a))!=0,rbh=np.arange(len(a))!=1)
    x = dict(hypotheses(z))
    assert len(x)==40
    assert np.flatnonzero(x["short:all:either"]).tolist()==[1,2,4,5,6]
    assert np.flatnonzero(x["concordant:strict:both"]).tolist()==[2,4,6]
    assert np.flatnonzero(x["narrow:strict:both"]).tolist()==[2,4]
    assert rank(z)[0]==4
