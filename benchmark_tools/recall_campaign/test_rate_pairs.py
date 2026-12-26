import numpy as np
from rate_pairs import anchors,deficit,relative,compare,layout,populate


def test_score_scale_and_untrusted_scores():
    a=np.array([5.,0.,12.])
    s=np.array([10.,12.,10.])
    d=deficit(a,a,s,s)
    assert np.allclose(d[[0,2]],[np.log(2),0]) and np.isnan(d[1])
    assert np.allclose(d,deficit(2*a,3*a,2*s,3*s),equal_nan=True)


def test_exclude_entire_panel_from_anchors():
    g=np.repeat(np.arange(4),3)
    sp=np.tile(np.arange(3),4)
    calls=np.arange(0,12,3)*13+1
    lengths=np.array([50,50,50]*3+[50,10,50])
    pool=anchors(g,sp,lengths,calls,[1])
    assert list(pool)==[1,79]
    d,n=relative(calls,sp,pool,np.arange(4,dtype=float),min_n=2)
    assert n==1 and np.isclose(d[1],1)
    assert np.isnan(relative(calls,sp,pool,np.ones(4))[0]).all()
    assert np.isnan(compare([],[],[1])[1])


def test_spanning_controls_require_half_cross_coverage():
    g=np.array([0,0,1,1,1],np.int32)
    sp=np.arange(5,dtype=np.int32)
    item=dict(a=np.array([0]),b=np.array([1]))
    data,jobs,wanted,std=layout(g,g,sp,np.full(5,250),np.array([1,13,14,19]),
                                np.zeros(5,bool),[("test",item,None)])
    assert not len(std)
    loss=np.full(len(wanted),np.nan)
    loss[np.searchsorted(wanted,[1,2,3])]=2.
    populate(data,jobs,wanted,loss)
    assert np.isnan(data["test"]["excess_fast"][0])
    loss[np.searchsorted(wanted,4)]=2.
    populate(data,jobs,wanted,loss)
    assert data["test"]["excess_fast"][0]==1
    assert np.isclose(data["test"]["excess_shrink"][0],np.sqrt(2))
