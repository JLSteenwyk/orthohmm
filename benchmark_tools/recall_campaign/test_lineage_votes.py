import numpy as np
from orthohmm.recovery_evidence import Leaders
from lineage_votes import plans,coverage


def test_coverage_does_not_double_count_repeated_core():
    g=np.array([0,0,0,0,1])
    sp=np.array([1,1,2,2,1])
    covered,c,t=coverage(g,sp,g==0,np.array([0,0,0,3,4]))
    assert covered.tolist()==[False,False,True,True,False]
    assert c[:2].tolist()==[1,0] and t[:2].tolist()==[2,1]


def test_all_copies_must_be_placeable():
    sp=np.array([*range(10),*range(10),10,11])
    g=np.zeros(len(sp),np.int32)
    comp=np.array([0]*10+[10]*10+[20,21],np.int32)
    targets=np.array([1,2,3,11,12,3,14],np.int32)
    h=Leaders(np.array([0]*21+[3,7]),targets,np.ones(7),np.zeros(7))
    d={key:(v,n) for key,v,n in plans(g,sp,h,comp)}
    assert d["v1_1.0_0"][1]==0 and d["v0_1.0_0"][1]==0
    a,n=d["v3_0.75_1"]
    assert n==1 and a[-1]==a[10] and a[-2]==a[0] and a[0]!=a[10]
    h.runner_up[-1]=.99
    assert all(n==0 for _,_,n in plans(g,sp,h,comp))
