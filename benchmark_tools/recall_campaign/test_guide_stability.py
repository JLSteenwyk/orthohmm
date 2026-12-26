import numpy as np
import pytest
from guide_stability import alternatives,distances


def test_locus_deletion_against_direct_recalculation():
    rng = np.random.default_rng(13)
    sp = np.repeat(np.arange(4),6)
    loci = np.tile([0,0,1,2,2,2],4)
    raw = rng.integers(0,14,(len(sp),)*2)
    raw[::3,::2] = 17
    scale = rng.integers(10,21,len(sp))
    saved = raw.copy()
    v = alternatives(raw,sp,loci,scale)
    np.testing.assert_array_equal(raw,saved)
    for drop in (-1,0,1,2):
        g = [np.flatnonzero((sp==i)&(loci!=drop)) for i in range(4)]
        m = np.array([[np.minimum(1,raw[np.ix_(a,b)].max(axis=1)/scale[a]).mean()
                       for b in g] for a in g])
        expected = 1-(m+m.T)/2
        np.fill_diagonal(expected,0)
        np.testing.assert_array_equal(distances(*v,sp,loci,drop),expected)
    loci[:6] = 7
    with pytest.raises(ValueError):
        alternatives(raw,sp,loci,scale)
