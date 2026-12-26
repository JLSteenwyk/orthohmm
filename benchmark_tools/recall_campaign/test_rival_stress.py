import numpy as np
import rival_stress as match


def test_no_challenge_when_no_proposals():
    g = np.arange(3)
    x = match.decide(g,g,[(match.BASE,{},np.array([],np.int64))],{})
    assert np.array_equal(g,x[0]) and not len(x[1]) and x[2:]==(0,0)


def test_coverage_requires_both_sides_and_ignores_non_significant():
    g = np.array([0,0,1,1,2])
    sp = np.array([0,1,2,3,2])
    pairs = np.array([2,3,7,8])
    info = dict(a=np.array([0]),b=np.array([1]),n=np.array([4]))
    items = [(match.BASE,info,pairs)]
    for n in (0,1,2):
        keys = np.sort(np.r_[pairs,pairs%5*5+pairs//5,4,9])
        z = dict(keys=keys,score=np.ones(len(keys)),evalue=np.where(np.isin(keys,[4,9][n:]),1e-4,0.))
        new,added,count,rejected = match.decide(g,sp,items,z)
        assert rejected==n and count==(n<2)
        assert (new[0]==new[2])==(n<2)
        assert added.tolist()==[[2,3,7,8],[3,7,8],[]][n]
