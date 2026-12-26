import numpy as np

from tail_score import close,rec,features,projections
from tail_trees import empty


def case():
    # x=0 and y=2 have preferred representatives u=1 and v=3.
    sp = np.array([0,0,1,1],np.int32)
    h = rec.Leaders(np.arange(0,9,2,dtype=np.int64),np.array([1,3,0,3,1,3,1,2],np.int32),
                    np.array([20,15,20,15,10,11,15,11],np.float32),np.zeros(8,np.float32))
    return sp,h,np.array([2,3,6,7],np.int64)


def test_rectangle():
    sp,h,keys = case()
    assert close(sp,h,keys).all()
    assert not close(sp,h,keys[:3])[0].any()
    h.score[0] = 14
    assert list(close(sp,h,keys)[0])==[True,True,True,False]
    h.target[3] = 2
    assert list(close(sp,h,keys)[0])==[True,False,False,False]


def test_missing(tmp_path):
    sp,h,_ = case()
    assert empty(tmp_path,["A"],len(sp))==(0,0)
    g = np.arange(4,dtype=np.int32)
    e = features(g,np.empty(0,np.int64),sp,h,dict(np.load(tmp_path/"A.npz")))
    rows = list(projections(g,{"A":e}))
    assert len(rows)==22 and all(np.array_equal(g,r[1]) and not len(r[2]) for r in rows)
