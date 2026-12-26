import numpy as np
from teacher_fit import separate,fit,bins


def test_whole_parent_split_and_reproducible_fit():
    group=np.repeat(np.arange(100),10)
    chosen=separate(group)
    assert not set(group[chosen])&set(group[~chosen]) and chosen.sum()==800
    assert np.array_equal(separate(group[::-1]),chosen[::-1])
    x=np.random.default_rng(10).random(size=(len(group),3))
    y=x[:,0]>.4
    score=fit(x,y,group,"parent").predict_proba(x)[:,1]
    np.testing.assert_array_equal(score,fit(x,y,group,"parent").predict_proba(x)[:,1])
    assert list(bins("parent",y,score,score))[0]["ppv"]>.97
