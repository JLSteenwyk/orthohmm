import numpy as np
import fragment_competition as c


def test_rival_independent_of_copy_order_and_external_taxa():
    g = np.array([0,1,1,2,3,4])
    sp = np.array([0,1,1,1,2,2])
    local = np.arange(len(g))
    x = np.array([0,0,0,1,1,0,1])
    y = np.array([1,3,2,4,0,4,5])
    score = np.array([2.,1.,1.99,3.,2.,1.,1.])
    for order in (np.arange(len(x)),np.arange(len(x))[::-1]):
        b,r = np.zeros((6,3)),np.zeros((6,3))
        w = np.full((6,3),-1,np.int32)
        c.update(b,r,w,local,g,sp,x[order],y[order],score[order])
        assert b[0,1]==2 and r[0,1]==1 and w[0,1]==1
        m,v = c.evidence(b,r,w,local,g,sp,c.composition(g,sp)[3],x[:1],y[:1],score[:1],score[:1])
        assert m[0]==.5 and v.tolist()==[[1,0]]
        w[0,2] = 4
        _,v = c.evidence(b,r,w,local,g,sp,c.composition(g,sp)[3],x[:1],y[:1],score[:1],score[:1])
        assert v.tolist()==[[0,1]]


def test_coverage_across_overlapping_proposals():
    g = np.array([0,0,1,2])
    sp = np.array([0,0,1,2])
    k = np.array([1,2])
    z = c.summarize(g,sp,k,np.array([0,1,0,1]),np.array([2,2,3,3]),
                    np.array([1.,0.,.1,.2]),np.zeros((4,2),np.int32))
    m = c.guards(z)
    assert m["taxa"].all() and m["copies"].tolist()==[False,True]
    assert not m["dominant"].any()
