import numpy as np

from seq_ambiguity import classify,prepare,fill,signature


def test_blocks_do_not_confuse_unrelated_copies_or_zero_scores():
    sp = np.array([0,1,2,0,1,2])
    g,idx,start,offset,active,rank = prepare(np.array([6,6,6,6,6,77]),sp)
    mx = fill(g,offset,rank,np.array([1,0,0,3,4,5]),np.array([0,1,4,1,3,1]),np.array([1.,.2,2.,2.,2.,4.]))
    sig = signature(g,idx,start,offset,rank,sp,mx,np.array([1,2,4,8]))
    assert classify(sig)["copies"].tolist()==[2,1,2,1]
    assert sig[0,4]==2 and sig[2,6]==1 and sig[1,6]==0
    assert np.array_equal(active,[0])
