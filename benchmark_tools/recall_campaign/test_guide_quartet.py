import numpy as np
import pytest
from guide_quartet import depths,compute,retained,representatives


def trial(lca,affinity):
    u,v = np.array([[0,1]]),np.array([[2,3]])
    return compute(u,v,affinity,depths(lca,4))


LCA = np.array([[0,6,4,6],[6,1,6,5],[4,6,2,6],[6,5,6,3]])
MATCH = np.array([[0,1,2,1],[1,0,1,2],[2,1,0,1],[1,2,1,0.]],float)


def test_crossed_and_ambiguous():
    assert trial(LCA,MATCH).tolist()==[0,0,0,0,1,0,0,1,0,0]
    order = [0,2,1,3]
    assert trial(LCA,MATCH[np.ix_(order,order)])[5]==1
    aligned = LCA[np.ix_(order,order)]
    with pytest.raises(ValueError):
        trial(aligned,MATCH)
    np.fill_diagonal(aligned,np.arange(4))
    assert trial(aligned,MATCH)[1]==1
    assert trial(np.where(LCA>=4,4,LCA),MATCH)[0]==1
    assert trial(LCA,MATCH*0.)[3]==1
    assert trial(LCA,np.where(MATCH==2,-np.inf,MATCH))[2]==1


def test_offset_and_scale():
    x=np.array([5.,8.,.1,-10.])
    assert np.array_equal(trial(LCA,MATCH),trial(LCA,MATCH+x[None,:]+x[:,None]))
    assert trial(LCA,MATCH*.01)[4]==1 and trial(LCA,MATCH*.01)[7]==0


def test_retained_multiple_sources_no_islands_and_median_choice():
    old=np.array([1,2,3,3,3,4,5])
    after=np.array([0,0,0,0,0,1,1])
    pairs=retained(old,after,after==1)
    assert pairs["a"].tolist()==[1,1,2] and pairs["b"].tolist()==[2,3,3]
    assert representatives(old,np.zeros(7,int),np.array([1,2,10,100,50,12,7]),[3])[3]==[4]
    with pytest.raises(ValueError):
        retained(after,old,after==1)
