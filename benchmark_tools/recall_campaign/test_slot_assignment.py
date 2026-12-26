from itertools import permutations
import numpy as np
import pytest
import slot_assignment as method


def brute(a):
    n = max(a.shape)
    b = np.zeros((n,n))
    b[:len(a),:a.shape[1]] = a
    return max(sum(b[i,j] for i,j in enumerate(p)) for p in permutations(range(n)))


def test_margins_exact_for_rectangular_sparse_assignment_and_ties():
    rng = np.random.default_rng(735)
    for shape in ((1,1),(1,2),(2,1),(2,4),(4,3),(4,4)):
        for _ in range(15):
            a = rng.integers(0,4,size=shape).astype(float)
            best = brute(a)
            x,y,z = method.exclusion(a)
            assert a[x,y].sum()==best
            for i,j,margin in zip(x,y,z):
                b = a.copy()
                b[i,j] = 0
                assert margin==pytest.approx((best-brute(b))/a[i,j])
    assert method.exclusion(np.ones((2,2)))[2].tolist()==[0,0]


def test_assignment_includes_second_choices_and_oversized_blocks_abstain():
    x,y = np.array([1,1,2,3]),np.array([4,5,4,6])
    w = np.array([[10.,1.],[9.,.4],[8.,.5],[1.,1.]])
    values,skipped,stats = method.assignments(x,y,w)
    assert not skipped.any()
    assert stats["components"]==2
    np.testing.assert_allclose(values[:,0],[0,7/9,7/8,1])
    np.testing.assert_allclose(values[:,1],[.1,0,0,1])
    values,skipped,stats = method.assignments(x,y,w,cap=1)
    assert skipped.tolist()==[True,True,True,False]
    assert stats["oversized_blocks"]==1 and not values[:3].any()


def test_taxon_slots_and_invalid_calls():
    first,second = method.slots(np.array([1,2,6]),np.array([0,2,1,2]))
    assert first.tolist()==[2,1,8] and second.tolist()==[3,6,4]
    with pytest.raises(ValueError):
        method.slots(np.array([7]),np.array([0,2,1,2]))
