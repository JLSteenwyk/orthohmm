import numpy as np
from marker_null import formation, limit, shuffled, SpeciesSequences, winners


def test_shuffle_does_not_permute_across_borders():
    original = SpeciesSequences("z", ["a","b"], np.arange(7), np.array([0,3]), np.array([3,4]))
    null = shuffled(original,np.random.default_rng(1))
    assert np.array_equal(original.flat_sequences,np.arange(7))
    assert np.array_equal(np.sort(null.flat_sequences[3:]), np.arange(3,7))


def test_null_respects_ties_and_sparse_groups():
    assert limit(np.ones(9), np.zeros(100)) is None
    assert limit(np.ones(10), np.zeros(100)) == 1
    assert limit(np.ones(10), np.ones(1)) is None
    score = np.array([[1., 1.], [2., 1.]])
    assert winners(score)[1].tolist() == [False, True]


def test_joined_marker_preserves_nonoverlapping_genes():
    groups = [[0,1],[2,3],[4,5]]
    sp = np.array([0,1,2,3,0,1])
    got, joins = formation(groups, sp, [(2.,0,2), (1.,3,4)])
    assert joins == 1
    assert sorted(got) == [[0,1,2,3], [4,5]]
