import numpy as np
from orthohmm.recovery_evidence import Leaders
from residual_votes import pool,plans


def test_only_unanimous_taxa_count_and_ties_fail():
    a,b,c=pool(12,np.array([0]*6+[1,1]),np.array([0,0,1,1,2,3,0,1]),
               np.array([3,3,3,4,4,4,3,4]),4)
    assert (a[0],b[0],c[0])==(4,2,4)
    assert (a[1],b[1],c[1])==(-1,1,2)
    assert (a[2],b[2],c[2])==(-1,0,0)


def test_residual_but_not_core_can_propagate():
    sp=np.array([*range(10),*range(10),10,11])
    g=np.zeros(len(sp),np.int32)
    comp=np.array([0]*10+[10]*10+[20,21],np.int32)
    h=Leaders(np.array([0]*21+[3,3]),np.array([1,2,3]),np.ones(3),np.zeros(3))
    x=np.array([1,1,20])
    y=np.array([20,21,21])
    gap=np.array([1.,1.,.16])
    a={key:(v,n) for key,v,n in plans(g,sp,h,comp,x,y,gap)}
    assert a["parallel_1_1_1.0_0"][1]==0
    lab,count=a["all_1_3_0.6_0"]
    assert count==1 and lab[-1]==lab[-2]==lab[0]!=lab[10]
    assert not any(n for _,_,n in plans(g,sp,h,comp,x,y,gap-.02))
