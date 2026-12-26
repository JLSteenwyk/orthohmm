import numpy as np
import pytest

from seq_partners import policies,proposals,group_stats


def run(within=(5.,3.),cross=(14.,6.,4.,10.),order=None):
    sp = np.array([0,0,1,1,2,2])
    w = np.zeros((6,6))
    w[0,1],w[2,3] = within
    w[0,2],w[0,3],w[1,2],w[1,3] = cross
    if order is None:
        order = np.arange(6)
    h = w[order,:][:,order]
    x,y = np.nonzero(h)
    g = np.array([0,0,0,0,0,1])
    keys,features,n = proposals(g,sp[order],(x,y,h[x,y]),group_stats(g,sp[order]))
    assert n==4
    kept = {}
    for label,mask in policies(features):
        kept[label] = set(tuple(sorted((order[a],order[b]))) for a,b in zip(*divmod(keys[mask],6)))
    return kept


def test_two_reciprocal_anchors_and_both_intersections():
    truth = run()
    assert truth["observed:0.30"]=={(1,2),(0,3)}
    assert truth["guard:0.50"]==set()
    assert truth==run(order=np.array([3,0,2,1,4,5]))
    assert all(not links for links in run(cross=(1.,1.,1.,1.)).values())


def test_protect_recent_inparalogs_and_non_unique_anchors():
    assert not run(within=(10.,3.))["guard:0.00"]
    assert run(within=(10.,3.))["anchor:0.00"]
    assert not run(within=(0.,3.))["observed:0.00"]
    assert run(within=(0.,3.))["guard:0.00"]
    assert not run(cross=(6.,6.,1.,7.))["anchor:0.00"]
    assert run(cross=(6.,6.,1.,7.))["alternative"]=={(1,2)}


def test_no_duplicated_taxon_overflow_or_score_inversion():
    a,b,w = np.array([1]),np.array([0]),np.array([1.])
    g,sp = np.zeros(257,dtype=int),np.arange(257)%2
    keys,f,n = proposals(g,sp,(a,b,w),group_stats(g,sp))
    assert not len(keys) and not n and len(list(policies(f)))==16
    with pytest.raises(ValueError):
        list(policies(np.array([[0.,.5,.4]])))
