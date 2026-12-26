import numpy as np
from defer_terminal import shortlist,direct,model


def test_defer_does_not_drop_rivals_or_ties():
    u = np.array([0,1,3,4,5,6,8])
    v = np.array([1,2,4,5,10,7,9])
    e = np.array([1e-6,1e-6,1e-6,1e-6,.04,1e-4,1e-7])
    length = np.full(len(u),40)
    score = np.array([20.,22.,18.,18.,23.,45.,19.])
    ix = shortlist(u,v,length,length,score,e,np.arange(len(u))==1,11)
    assert ix.tolist()==[6]


def test_defer_matches_direct_known_residues():
    emit = np.full((9,20),-5,np.int8)
    emit[:,0] = 7
    insert = np.full(20,-1,np.int8)
    trans = np.array([0,-2,-2,-1,-1,-1,-1],np.int32)
    flat = np.r_[np.zeros(8,np.uint8),np.ones(8,np.uint8)]
    off = np.array([0,8],np.int64)
    width = np.array([8,8],np.int32)
    batch = direct(emit,np.array([0]),np.array([9]),insert,trans,flat,off,width,
                   np.array([0,1]),np.array([0,0]))
    for i in range(2):
        np.testing.assert_array_equal(batch[i],model.span._span_one(emit,insert,trans,flat[8*i:8*i+8],0))
    assert batch[0,5]==8 and batch[1,5]==0
