import numpy as np
import pytest

from screen_signed import choices,partitions


def test_signed_cardinality_and_scope():
    assert len(list(choices({})))==37
    f = {k:np.array(val) for k,val in dict(parent=[4,7],shared=[5,12],
          held=[.85,1],joint=[3,6],lost=[.09,.01],broad=[1,4],
          gap=[.1,.08],unknown=[0,1]).items()}
    cuts = dict(choices(f))
    assert len(cuts)==37 and cuts["balanced_3_0.8"].tolist()==[4,7]
    assert cuts["broad_3_0.0"].tolist()==[7]
    assert len(cuts["strict_3_0.0"])==0


def test_never_split_touched_parent():
    g = np.array([0,0,1,1,2,2])
    merged = np.array([0,0,0,0,2,2])
    touched = g<2
    signs = np.array([-1,1,-1,1,-1,1])
    cuts = [("all",np.arange(3))]
    (name,a,events),=partitions(g,signs,merged,touched,cuts)
    assert name=="all" and events==dict(splits=1,blocked=2,moved=1)
    assert a.tolist()==[0,0,0,0,8,2]
    touched[0]=False
    with pytest.raises(ValueError):
        list(partitions(g,signs,merged,touched,cuts))
    with pytest.raises(ValueError):
        list(partitions(g,abs(signs),g,np.zeros(len(g),bool),cuts))
