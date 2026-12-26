import numpy as np
import pytest
import conditional_graph as c


def test_fit_upper_signal_and_sparse_case():
    x=np.linspace(2,6,1200)
    y=.37*x+1.2
    a,b,n,k,fallback=c.fit(x,y)
    assert a==pytest.approx(.37) and b==pytest.approx(1.2)
    assert (n,k,fallback)==(6,60,False)
    a,b,n,k,fallback=c.fit(x[:101],y[:101])
    assert (a,n,k,fallback)==(.5,1,6,True)
    assert c.fit(np.ones_like(x),y)[-1]
    with pytest.raises(ValueError):
        c.fit(x,y*np.nan)


def test_single_species_and_two_directions():
    sp=np.array([0,0,1])
    q=np.array([0,1,0,2,2])
    t=np.array([0,0,2,1,0])
    s=np.array([5.,3.,2.,4.,1.])
    lens=np.array([100,144,64])
    v,records=c.calibrate(sp,q,t,s,lens)
    assert v==pytest.approx([5.,1.,.5,1.,.25])
    assert [(r["a"],r["b"],r["n"]) for r in records]==[(0,0,1),(0,1,3)]
    with pytest.raises(ValueError):
        c.calibrate(sp,q,t,s,np.zeros(3,int))
    with pytest.raises(ValueError):
        c.calibrate(sp,q,t,-s,lens)
    with pytest.raises(ValueError):
        c.calibrate(sp,q,t,s/np.pi,lens)


def test_graph_intersection():
    records=[dict(a=0,b=1,slope=.5,sparse=False,integer_match=3,n=3)]
    sp=np.array([0,1,0,1])
    old=dict(x=np.array([1,0]),y=np.array([2,1]))
    data=c.describe(records,sp,np.array([0,0]),np.array([1,2]),np.ones(2),old)
    assert data["added"]==data["lost"]==data["shared"]==data["cross"]==1
    with pytest.raises(ValueError):
        c.describe(records,sp,np.array([0,0]),np.array([1,1]),np.ones(2),old)
