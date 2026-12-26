import numpy as np
import pytest

from profile_link import cross,policies,predictions


def test_whole_root_call_set_has_every_ordered_cross_pair_once():
    g=np.array([0,1,0,2,1])
    keys=cross(np.array([0]),np.array([1]),np.argsort(g),np.r_[0,np.cumsum(np.bincount(g))])
    assert keys.tolist()==[1,4,7,14]


def test_sister_and_single_copy_scopes_disallow_transitivity_and_overlap():
    flag=np.array([False,True,False])
    rate=np.ones(3)
    z=dict(x=np.array([0,1,2]),y=np.array([1,2,3]),overlap=flag,eligible=~np.zeros(3,bool),
           simple=np.array([True,True,False]),separate=np.array([False,True,True]),coverage=rate,
           seq_coverage=rate,raw=rate*100,sequence=rate*100,ratio=rate,effective=rate*2,
           reverse=rate*2,reciprocal=~flag,both=~flag)
    for tag in ("raw","excess","seq"):
        for domain in ("all","disjoint"):
            z[domain+"_"+tag]=rate
    masks=dict(policies(z))
    assert len(masks)==126 and not any(use[1] for use in masks.values())
    assert masks["either_raw_all_independent"].tolist()==[True,False,True]
    z["overlap"][1]=False
    with pytest.raises(ValueError,match="Conflicting"):
        list(predictions(np.arange(4),z))
