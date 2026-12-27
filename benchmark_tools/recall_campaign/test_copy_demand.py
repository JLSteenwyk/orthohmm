import pytest

from copy_demand import arm, size_stats


def test_raw_tree_burden_is_not_number_of_groups():
    a = tuple(range(235))
    lengths = dict.fromkeys(a,2)
    lengths[0] = 3
    r = size_stats([a],lengths)
    assert (r["genes"], r["residues"], r["possible_pairs"]) == (235,471,235*117)
    assert r["above234"] == 1 and r["above234_aa"] == 471
    assert size_stats([], {})["largest"] == 0
    with pytest.raises(ValueError):
        arm("wrong", None, None)
