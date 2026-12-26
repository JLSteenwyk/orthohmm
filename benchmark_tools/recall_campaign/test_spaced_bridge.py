import numpy as np
from spaced_bridge import margins, features, assemble, policies
from scope import composition


def test_rival_in_either_direction_and_ties():
    sp=np.array([0,0,1,1])
    old=(np.array([0,2]),np.array([3,1]),np.array([5.,6.]))
    new=(np.array([0,3]),np.array([2,1]),np.array([5.,8.]))
    gap,reciprocal=margins(sp,[old,new])
    assert gap.tolist()==[-1.,1.]
    assert not reciprocal.any()
    x=np.array([0,2,0])
    gap,rev=margins(sp,[(x,np.array([2,0,3]),np.array([8.,8.,8.]))])
    assert gap[0]==gap[1]==0. and rev[0]


def test_independent_votes_and_no_transitive_join():
    sp=np.arange(6,dtype=np.int32)
    g=np.array([0,0,1,1,2,2])
    n,_,_,masks=composition(g,sp)
    x=np.array([0,1,2])
    y=np.array([2,2,4])
    h=dict(x=x,y=y,score=np.array([4.,4.,9.]),reciprocal=np.zeros(3,bool),
           span=np.full(3,50),gap=np.ones(3),e=np.full(3,1e-20))
    prior=[(x[:1],y[:1],np.ones(1))]
    f=features(sp,g,np.ones(3,bool),masks,n,np.full(6,80.),h,prior)
    assert f["old_hits"].tolist()==[1,1,0]
    assert len(list(policies(f)))==36
    for require,expected in ((True,[0,0,0,0,2,2]),(False,[0,0,1,1,1,1])):
        labels,changed,added,joins=assemble(f,np.ones(3,bool),require,g,n,masks)
        assert labels.tolist()==expected and added==4 and joins==1
        assert changed.sum()==4
