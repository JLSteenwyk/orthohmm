import numpy as np

import complement_replay as decision


def test_competition_precedes_support_veto_and_prior_endpoint_exclusion():
    g = np.arange(6)
    sp = np.array([0,1,1,2,3,2])
    # 0-2 lower score, cannot become winner after veto of 0-1.
    # 3-4 cannot be added because 4 already has 5 in taxon 2.
    base = np.array([1,2,22])
    p = np.array([.99,.985,.98])
    empty = np.array([],np.int64)
    c,d = decision.ranks(g,sp,np.array([29]),base,p,np.array([2,22]),np.array([3,4]),np.array([4]),empty)
    assert c.size==0 and d.tolist()==[4,3]
    c,d = decision.ranks(g,sp,empty,base,p,base,empty,empty,empty)
    assert c.tolist()==[1,22] and not len(d)
