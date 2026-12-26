import numpy as np

from local_score import candidates,choices,strata


def test_intersection_is_conservative_and_not_a_union():
    z = dict(keys=np.array([1,2,3]),flags=np.array([1,3,7],np.uint8),
             old=np.array([True,False,True]),rbh=np.array([True,True,False]),direct=np.ones(3,bool))
    assert len(list(strata(z)))==9
    assert dict(candidates(z))["strict:kept"].tolist()==[False,False,True]
    assert dict(candidates(z))["unanimous:novel"].tolist()==[False,True,False]
    g = np.arange(4)
    tests = {label:extra.tolist() for label,_,extra,*_ in choices(g,g,np.array([],int),z)}
    assert len(tests)==30 and tests["unanimous:all:4"]==[2,3]
    assert tests["strict:anchor:2"]==[]
