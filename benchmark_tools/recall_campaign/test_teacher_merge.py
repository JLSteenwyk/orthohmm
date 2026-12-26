import numpy as np
from teacher_merge import inventory,selected


def test_accepted_links_do_not_transitively_assign_pairs():
    g=np.array([1,1,4,5,0,3])
    sp=np.array([0,1,2,0,1,2])
    # In descending order: 1-2 then 2-3 then 3-4. Two pre-existing
    # copies from taxa 0 and 1 prevent a full union under cap 1.
    k=np.array([8,15,22])
    state=inventory(g,sp,k)
    a,old,n=selected(g,k,state,np.arange(3),1)
    assert old.tolist()==[8,22] and n==2
    assert a[0]==a[2]!=a[3] and a[5]==g[5]
    b,hits,n=selected(g,k,state,np.arange(3),2)
    assert b[0]==b[4] and np.array_equal(hits,k) and n==3
    assert np.array_equal(selected(g,k,state,np.arange(3),1)[0],a)
