from itertools import combinations
from collections import Counter
import numpy as np
import pytest

from capacity import capacity, maximum
from capacity_audit import certify, relaxation
from scipy.sparse import csr_matrix


def test_double_capacity_does_not_allow_double_counting_the_same_choice():
    data = [np.array(v) for v in ([0]*4,[0]*4,[1]*4,[2]*4,[3,3,4,5],[True]*4)]
    for copies, best in [(1,2),(2,3),(3,4),(8,4)]:
        counts, cert = relaxation(*data,1,copies)
        assert counts.tolist()==[best]
        assert cert["caps"] @ cert["cover"] == best
    data[-1][:] = False
    assert relaxation(*data,1,2)[0].tolist()==[2]


def test_certificate_rejects_cheating_on_either_side():
    mat = csr_matrix([[1,1]])
    options = [mat,np.array([3]),np.array([1,1])]
    with pytest.raises(ValueError, match="cover"):
        certify(*options,np.array([1]),np.array([1,1]))
    with pytest.raises(ValueError, match="matching"):
        certify(*options,np.array([2]),np.array([3,3]))
    with pytest.raises(ValueError, match="gap"):
        certify(*options,np.array([1]),np.array([3,3]))


def test_sparse_matching_chooses_greater_weight_even_if_smaller_cardinality():
    assert maximum([3, 3, 3, 3, 4], [7, 7, 7, 8, 7]) == 3
    assert maximum([3, 3, 3, 3, 3, 4, 4], [7, 7, 7, 8, 8, 7, 7]) == 4


def test_capacity_does_not_count_taxon_orientation_twice():
    arrays = map(np.array, [[0,0,0,1], [0,1,2,1], [1,0,0,0], [2,3,4,5], [7,2,2,2]])
    assert capacity(*arrays, 2).tolist()==[2,1]
    with pytest.raises(ValueError,match="Same-species"):
        capacity(*[np.array([0])]*5,1)


def test_sparse_matching_agrees_with_exhaustive_subsets_on_small_graphs():
    rng = np.random.default_rng(2612)
    for _ in range(30):
        a, b = rng.integers(0,4,(2,8))
        links = Counter(zip(a,b))
        answers = [sum(links[p] for p in pick) for k in range(1,5) for pick in combinations(links,k)
                if len({x for x,y in pick})==len({y for x,y in pick})==k]
        assert max(answers)==maximum(a,b)
