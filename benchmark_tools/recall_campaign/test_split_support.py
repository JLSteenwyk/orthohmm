import numpy as np
import pytest

from reference import Reference
import split_support as s


def test_every_union_pattern():
    target = np.arange(1, 256, dtype=np.int64)
    parts = [target[(target & (1 << j)) != 0] for j in range(8)]
    keys, masks = s.combine(parts)
    np.testing.assert_array_equal(keys, target)
    np.testing.assert_array_equal(masks, target)
    assert list(s.design().values()) == [1 << j for j in range(8)]


def test_duplicate_or_out_of_bounds():
    a = [np.array([2, 3], np.int64)] * 8
    for bad in [a[:-1], a[1:] + [np.array([3, 3])], a[:-1] + [a[-1][::-1]]]:
        with pytest.raises(ValueError):
            s.combine(bad)
    for values in ([1], [9]):
        with pytest.raises(ValueError):
            s.positions(a[0], np.array(values))


def test_weighted_units_and_ineligible_positives():
    ref = Reference("SwissTrees", [("a", 0, 2, True, True), ("a", 1, 3, False, True),
                                    ("b", 0, 2, True, True), ("b", 0, 1, True, False),
                                    ("b", 0, 3, True, False)], np.array([0, 0, 1, 2]))
    cells = s.units(ref, np.array([2, 7, 11]), np.array([5, 16, 58], dtype=np.uint8))
    assert cells[5].tolist() == [[1, 0], [1, 0]]
    assert cells[0].tolist() == [[0, 0], [2, 0]]
    assert cells[16].tolist() == [[0, 1], [0, 0]]
    assert cells.sum() == 5


def test_vgnc_exclusion_depends_on_species():
    ref = Reference("VGNC", [("a", 0, 2, True, True), ("b", 1, 3, True, False)], np.array([0, 0, 1, 1, 2]))
    ref.vgnc = {0: "a", 1: "b", 2: "a", 3: "b", 4: "c"}
    for i, j in ref.vgnc.items():
        ref.species_labels[ref.sp[i]].add(j)
    cells = s.units(ref, np.array([2, 3, 4, 7]), np.array([1, 16, 7, 1], dtype=np.uint8))
    assert cells[1, 0].tolist() == [1, 1]
    assert cells[16, 0].tolist() == [0, 1]
    assert cells[0, 0].tolist() == [1, 0]
    assert cells[7].sum() == 0
