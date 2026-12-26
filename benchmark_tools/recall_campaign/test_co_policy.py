import numpy as np

from co_policy import choices


def test_no_unsupported_calls_and_original_memberships_preserved():
    # 0,1 single-species copies of a clade with one copy each in taxa 1 and 2.
    # 3 was already assigned to 2: no calls are propagated transitively.
    z = dict(keys=np.array([2,6]),gap=np.array([.8,.9]),floor=np.array([.2,.05]),
             affinity=np.array([.1,.1]),direct=np.array([True,False]),
             tree=np.array([False,True]),rbh=np.array([True,False]))
    g = np.array([0,1,2,2],np.int32)
    sp = np.array([0,0,1,2])
    cases = {label:(after,extra.tolist(),n) for label,after,extra,n,_ in choices(g,sp,np.array([11]),z)}
    assert len(cases)==36
    assert cases["all:any:1"][1:]==([2],1)
    assert cases["all:any:2"][1:]==([2,6],2)
    assert cases["all:tree:4"][1:]==([6],1)
    assert cases["floor:tree:2"][1:]==([],0)
    assert np.unique(cases["local:either:2"][0]).size==1
    assert not np.array_equal(cases["all:any:2"][0],g)
