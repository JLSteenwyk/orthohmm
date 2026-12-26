import numpy as np
import pytest

from triplet_capacity import existing_sets, missing_sets


def test_joined():
    x = np.zeros((5,13),int)
    x[:,1:3] = [[0,4],[4,0],[4,2],[1,2],[1,2]]
    x[[0,1,2],3] = 1
    x[[2,3],4] = 1
    x[[0,3],6] = 4
    x[[0,3],10] = 1
    x[3,7] = x[3,11] = 1
    x[0,5] = 2
    m = {k:set(np.flatnonzero(v)) for k,v in missing_sets(x,10)}
    assert m["joined_conflict"] == {0,1}
    assert m["disjoint_conflict"] == {0}
    assert m["joined_unopposed"] == set()
    assert m["unopposed"] == m["both"] == m["multi_taxon"] == {3}
    assert m["alone_or_disjoint"] == {0,1,2,3}
    x[0,2] = 20
    with pytest.raises(ValueError):
        dict(missing_sets(x,10))


def test_roles():
    for n in (0,5):
        x = np.array([[1,0,0,0],[0,1,1,0],[0,0,1,0],[3,0,2,0],[0,1,0,0]])[:n]
        m = {k:set(np.flatnonzero(v)) for k,v in existing_sets(x)}
        assert m["conflict"] == (m["near_only"] | m["far_only"] | m["both"])
        assert m["no_agreement"] == ({1,2,4} if n else set())
        assert m["far_no_agreement"] == ({2} if n else set())
    assert not any(any(x) for x in dict(missing_sets(np.empty((0,13),int),2)).values())
