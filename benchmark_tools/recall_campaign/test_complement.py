import numpy as np

from complement import join,apply


def test_combination_priority_explicit_pairs_and_protected_groups():
    g = np.arange(5,dtype=np.int32)
    sp = np.array([0,1,0,2,3])
    h,c,x = np.array([1]),np.array([1,7]),np.array([2*5+3,3,7])
    # 0 retains its root label, but is touched as much as 1.
    a,p,n = join(g,sp,h,c,x,True)
    assert a[0]==a[1]!=a[2]==a[3]
    assert p.tolist()==[1,13] and n==2
    b,p,m = join(g,sp,h,c,x,False)
    assert len(set(b))==2 and m==3 and p.tolist()==[1,3,7,13]
    assert apply(b,sp,p,4)[2]==0
    assert apply(g,sp,np.array([7,1]),1)[1].tolist()==[7]
