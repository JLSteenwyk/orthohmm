import numpy as np
import pytest
from copy_clock import intact, distance, leaf_rate, project, describe


def test_skip_unaligned_bypass_but_preserve_tree_identity_checks():
    sp = np.array([0, 1])
    support = {"keys":np.array([1]), "mafft":np.array([True])}
    args = sp, sp, (np.zeros(4),np.ones(4)), support, np.full((1,7),np.nan)
    bypass = describe(*args, np.array([0,0]), "mafft", np.array([False]))
    assert not bypass["eligible"].any()
    with pytest.raises(ValueError):
        describe(*args, sp, "mafft", np.array([False]))


def test_disjoint_projection_respects_intact_previous_groups():
    group = np.array([0,0,2,3,4])
    shadow = np.array([0,2,2,-1,2])
    assert intact(group, shadow).tolist() == [False, False, True, False, True]
    out, joins = project(group, np.array([2*5+4]))
    assert joins == 1 and out[0] == out[1] != out[2] == out[4]
    with pytest.raises(ValueError):
        project(group, np.array([1]))


def test_duplicate_taxon_only_counts_once():
    sp = np.array([0, 1, 1, 2])
    x, y = np.array([0, 0, 0]), np.array([1, 2, 3])
    rate, n = leaf_rate(sp, x, y, np.array([1., 9., 3.]), np.ones(3, bool))
    assert rate[0] == 2 and n[0] == 2
    assert np.isfinite(distance(np.array([0., 1.]))).all()
    with pytest.raises(ValueError):
        distance(np.array([1.1]))
