import numpy as np
from context_transfer import infer


def test_assigned_to_singleton_recruitment_and_conflict_veto():
    g = np.array([0,0,2,3,4],np.int32)
    native = np.array([1])
    full = dict(pairs=np.array([2,8,13]),family=np.zeros(5,int),roots=np.zeros(5,int))
    assert infer(g,native,g,full)[2]==0
    full["pairs"] = np.r_[1,full["pairs"]]
    group,extra,n = infer(g,native,g,full)
    assert n==2 and extra.tolist()==[2,8]
    assert group.tolist()==[0,0,0,0,4]
    full["family"][0] = -1
    full["pairs"] = np.array([8,13])
    assert infer(g,native,g,full)[1].tolist()==[8]
