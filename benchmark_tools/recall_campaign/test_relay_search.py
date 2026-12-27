import numpy as np
import pytest

import relay_search as s


def reference(sp,a,w,k):
    def neighbors(x):
        used = {}
        for y in sorted(np.flatnonzero(a[x]),key=lambda y:(-a[x,y],y)):
            t = sp[y]
            if used.get(t,0)<2:
                yield y
                used[t] = used.get(t,0)+1
    for x in range(len(sp)):
        score = {}
        for z in list(neighbors(x))[:w]:
            for y in neighbors(z):
                if sp[x]!=sp[y] and not a[x,y]:
                    score.setdefault(y,[]).append(min(a[x,z],a[z,y]))
        seen = set()
        for y in sorted(score,key=lambda y:(-max(score[y])-.25*sum(score[y]),y)):
            if len(seen)>=k:
                break
            if sp[y] not in seen:
                seen.add(sp[y])
                yield x,y,len(seen)


@pytest.mark.parametrize("w,k",[(1,1),(3,2),(24,8)])
def test_full_consistency(w,k):
    rng = np.random.default_rng(71)
    for rep in range(12):
        sp = rng.integers(0,8,36,dtype=np.int32)
        x,y = np.nonzero(rng.random((len(sp),len(sp)))<.13)
        weights = rng.integers(1,6,len(x)).astype(float)
        csr = s.rc.graph(x,y,weights,len(sp))
        expected = list(reference(sp,csr.toarray(),w,k))
        assert list(zip(*s.nominations(sp,csr,w,k)))==expected


def test_no_pairs_and_ties():
    sp = np.arange(4,dtype=np.int32)
    for n in (1,4):
        empty = np.array([],np.int32)
        g = s.rc.graph(empty,empty,np.array([],float),n)
        assert len(s.nominations(sp[:n],g)[0])==0
    g = s.rc.graph(np.zeros(3,np.int32),np.arange(1,4),np.ones(3),4)
    x,y,k = s.nominations(sp,g)
    keys,ranks = s.unique(4,x,y,k)
    np.testing.assert_array_equal(keys,[6,7,11])
    np.testing.assert_array_equal(ranks,[[1,1],[2,1],[2,2]])
    with pytest.raises(ValueError):
        s.unique(4,np.array([0,0]),np.array([3,3]),np.ones(2))
    with pytest.raises(ValueError):
        s.nominations(sp,g,limit=0)
