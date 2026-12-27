import numpy as np
import pytest
from matched_frontiers import events,inputs,ratio,resample,score


def test_dominance_requires_a_strict_improvement_and_preserves_ties():
    x = ratio(np.array([[.8,.8,.8,.6,.9]]),np.array([[.9,.9,.8,.9,.7]]))
    keep,rank,best = events(x)
    assert keep.tolist()==[[True,True,False,False,True]]
    assert best.tolist()==[[True,True,False,False,False]]
    assert rank[0,:2].tolist()==[1.5,1.5]
    x[0,0,2] = np.nan
    with pytest.raises(ValueError):
        events(x)


def test_one_annotated_tree_is_not_a_bootstrap_population():
    x = np.array([[[5,0,5]],[[1,5,0]]],float)
    weights = np.array([.2,1.])
    for e in ("VGNC","TreeFam-A"):
        with pytest.raises(ValueError):
            score(e,x,weights,np.ones((1,2)))
    assert score("OrthoBench",x,weights,np.ones((1,2)))[0,0,0]==pytest.approx(2/7)
    assert score("SwissTrees",x,weights,np.ones((1,2)))[0,0,0]==pytest.approx((7/9+3/10)/2)


def test_complete_matched_blocks_preserve_perfectly_correlated_scores():
    data = [dict(configuration=k,index=i,weight=1,tp=i+1,fp=1,fn=1) for k in ("a","b") for i in range(4)]
    x,w = inputs(data,["a","b"])
    draws = resample("Three Kingdoms",x,w,600)
    assert draws.shape==(600,2,3)
    assert np.array_equal(draws[:,0,:],draws[:,1,:])
    assert np.array_equal(draws,resample("Three Kingdoms",x,w,600))
    for broken in (data[:-1],data[:-1]+[data[0]],data[:-1]+[dict(data[-1],weight=3)],
                   data[:-1]+[dict(data[-1],fn=2)]):
        with pytest.raises(ValueError):
            inputs(broken,["a","b"])
