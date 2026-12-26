import numpy as np
import pytest
from slot_veto import competitors,veto


def test_competitors_use_target_taxon_and_external_groups():
    g = np.array([0,1,1,2,3])
    sp = np.array([0,1,1,1,0])
    z = dict(keys=np.array([1,2,3,5,9,10,14]),score=np.array([40.,80.,39.,70.,60.,90.,50.]),
             evalue=np.array([1e-5]*6+[1e-4]))
    best,score = competitors(g,sp,np.array([1,2]),z)
    np.testing.assert_array_equal(best,[[39,39],[60,-np.inf]])
    np.testing.assert_array_equal(score,[[40,80],[70,90]])
    with pytest.raises(ValueError,match="Multiple"):
        competitors(g,sp,np.array([1,3]),dict(keys=np.arange(25),evalue=np.zeros(25),score=np.ones(25)))


def test_veto_keeps_every_member_and_both_directions():
    g = np.array([0,1,0,1,2,3])
    keys = np.array([1,3,8,15,29])
    rival = np.full((2,len(keys)),-np.inf)
    rival[1,1] = 85
    rival[0,-1] = 100
    score = np.full(rival.shape,100.)
    obs = {k:(mask.tolist(),v.tolist()) for k,mask,v in veto(g,keys,rival,score)}
    assert obs["close:whole"]==([False,False],[])
    assert obs["close:local"]==([True,False],[1,8,15])
    assert obs["stronger:whole"]==([True,True],keys.tolist())
    rival[0,0] = 20
    assert not next(veto(g,keys,rival,score))[1].any()
    assert list(veto(g,keys[:0],rival[:,:0],score[:,:0]))[-1][2].size==0
