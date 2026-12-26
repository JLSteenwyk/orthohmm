import numpy as np
import pytest
from calibration_pairs import features,contrast,FIELDS


def test_zero_lengths_equal_rivals_symmetric():
    sp = np.array(["s","t","s","v"])
    pair = np.array([[0,1],[2,3]])
    ids = list("ABCD")
    tree = "[&R]((A:0,B:0)0.6:0,(C:0,D:0)0.5:0);"
    high = np.array([True,False])
    z = features(tree,ids,sp,np.ones(4),pair,high)
    assert z.shape==(2,len(FIELDS)) and np.isfinite(z).all()
    assert np.array_equal(z,features(tree,ids,sp,np.ones(4),pair[:,::-1],high))
    assert z[0,FIELDS.index("copy_margin_low")]==0
    with pytest.raises(ValueError):
        features(tree,ids,sp,np.ones(4),np.array([[0,3]]),[True])


def test_nearest_excludes_the_current_gene():
    d = np.array([[np.inf,3,1,5],[3,np.inf,2,1],[1,2,np.inf,1],[5,1,1,np.inf]])
    sp = np.array([0,1,1,2])
    a,b,c,e,p,q = contrast(d,sp,np.array([0,0]),np.array([1,2]))
    assert a.tolist()==[-.5,.5] and b.tolist()==[1.,1.]
    assert p.tolist()==q.tolist()==[1.,1.]


def test_multifurcation_uses_the_whole_event_without_implicit_resolution():
    ids = list("ABCDE")
    sp = np.array(list("abcde"))
    pairs = np.array([[0,1],[0,2],[1,2]])
    def f(root):
        return features(root,ids,sp,np.ones(5),pairs,np.ones(3,bool))
    a = f("[&R]((A:1,B:2,C:3)0.8:0.1,(D:1,E:1):0.5);")
    b = f("[&R]((E:1,D:1):0.5,(C:3,B:2,A:1)0.8:0.1);")
    assert np.all(a[:,FIELDS.index("relative_span")]==np.float32(3/5))
    assert np.array_equal(a,b)
    sp[2] = "a"
    with pytest.raises(ValueError):
        f("[&R]((A:1,B:2,C:3)0.8:0.1,(D:1,E:1):0.5);")
