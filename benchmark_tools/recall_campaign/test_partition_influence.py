import numpy as np
import pytest

import partition_influence as pi


def test_exact_meet():
    rng = np.random.default_rng(3453)
    for n in (0,1,2,10,150):
        keys = np.sort(rng.choice(200,n,replace=False))
        data = rng.integers(0,3,size=(3,n))
        result = pi.signatures(keys,list(data))
        for i in range(n):
            assert result[i]==min(keys[np.all(data==data[:,i,None],axis=0)])
    with pytest.raises(ValueError):
        pi.signatures(keys,[])


def test_composition():
    raw = np.array([0,0,0,3,4])
    alt = np.array([0,0,2,3,4])
    data = dict(source=np.arange(3),owner=raw[:3],primary=alt[:3],
                drop=np.array([[0,0],[0,0],[2,0]]),boost=np.array([[0,0],[1,0],[1,0]]))
    results = dict(pi.alternatives(data,raw,alt,2))
    assert len(results)==8
    np.testing.assert_array_equal(results["full.only"],raw)
    np.testing.assert_array_equal(results["drop.only"],alt)
    np.testing.assert_array_equal(results["boost.only"],[0,1,1,3,4])
    np.testing.assert_array_equal(results["boost.primary"],np.arange(5))
    np.testing.assert_array_equal(results["both.only"],np.arange(5))
    with pytest.raises(ValueError):
        dict(pi.alternatives(data,raw,alt,3))
