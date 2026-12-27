from itertools import combinations

import numpy as np
import pytest

import score_stress as s


def test_gate_uses_score_units_not_decimal_digits():
    q = np.array([258] * 8)
    d = np.array([1_000_000] * 8)
    raw = np.arange(81, 89)
    got = s.gate_values(raw, q, d)
    assert set(got) == {-1, 0, 1, 2}
    for amount in (-1, 0, 1):
        assert np.array_equal(got <= amount, .134 * q * d * np.exp(-.3176 * (raw + amount)) < 1e-4)
    with pytest.raises(ValueError):
        s.gate_values(raw, q, d * np.nan)


def test_rank_changes_only_new_directions():
    data = (np.arange(3), np.arange(3) + 10, np.array([81, 82, 80]), np.array([3., 4., 5.]),
            np.array([0, -1, 1]), np.array([True, False, False]))
    for gate in (-1, 0, 1):
        for shift in (-1, 0, 1):
            (q, t, v), counts = s.perturb(data, gate, shift)
            assert len(q) == gate + 2 == counts["passed"] == counts["common"] + counts["novel"]
            assert np.array_equal(q + 10, t)
            expected = np.array([27., (82 + shift) / 4, (80 + shift) / 5])
            assert np.array_equal(v, expected[q])
    with pytest.raises(ValueError):
        s.perturb(data, 0, 2)


def test_full_and_cross_species_pair_intersections():
    first = np.array([1, 1, 1, 2, 2, 2, 2, 5], np.int32)
    second = np.array([7, 7, 1, 1, 1, 1, 2, 5], np.int32)
    sp = np.array([1, 1, 1, 0, 0, 2, 0, 1])
    same = [(i, j) for i, j in combinations(range(len(sp)), 2)
            if first[i] == first[j] and second[i] == second[j]]
    for a, b in ((first, second), (second, first)):
        row = s.shared_counts(a, b, sp)
        assert row["all_pairs"] == len(same)
        assert row["cross_pairs"] == sum(sp[i] != sp[j] for i, j in same)
    with pytest.raises(ValueError):
        s.shared_counts(first[:-1], second, sp)
