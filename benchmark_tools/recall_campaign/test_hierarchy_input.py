import numpy as np
from hierarchy_input import hits


def test_no_unrepresented_parents_and_distinct_directions():
    label = np.array([0,0,1,1,-1,-1])
    q = np.array([1,0,0,2,5,3,0,4])
    t = np.array([0,1,1,0,4,2,0,4])
    s = np.array([.45,.6,.2,.9,.7,.5,1.,2.])
    k,f,r = hits(label,q,t,s,chunk=2)
    assert k.tolist()==[1,15] and f.tolist()==[.6,0.] and r.tolist()==[.45,.5]
    assert hits(np.full_like(label,-1),q,t,s)[0].size==0
