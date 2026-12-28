import numpy as np
import pytest

import median_requests as study


def example():
    sp = np.array([0, 1, 0, 1, 2, 2, 2, 0, 1, 0, 1, 1, 2, 0, 1, 1], np.int32)
    groups = np.repeat(np.array([2, 4, 1, 7, 6], np.int32), [4, 1, 2, 5, 4])
    lengths = np.array([10]*7+[7, 7, 9, 10, 11]+[5, 6, 6, 7], np.int32)
    return groups, sp, lengths


def test_whole_cutoff_and_last_slot_only():
    groups, sp, lengths = example()
    selected, _, richness, rank = study.masks(groups, sp, lengths)
    assert np.flatnonzero(selected["original"]).tolist() == [0, 1, 2, 5, 6, 7, 9, 10]
    assert np.flatnonzero(selected["interior"]).tolist() == [5, 6, 9, 10]
    assert np.flatnonzero(selected["inclusive"]).tolist() == [0, 1, 2, 3, 5, 6, 7, 8, 9, 10, 11]
    assert np.flatnonzero(selected["opposite"]).tolist() == [1, 2, 3, 5, 6, 9, 10, 11]
    assert not selected["all"][4] and not selected["all"][12:].any()
    assert rank[[0, 1, 2, 3, 4, 5, 6]].tolist() == [0, 1, 2, -1, -1, 0, 1]
    audited = study.audit(groups, sp, lengths, selected)
    assert sum(x["families"] for x in audited) == 3
    counts = list(study.details(selected, groups, sp, lengths, richness))
    assert counts[0]["requests"] == 10 and counts[1]["requests"] == 13
    selected["inclusive"][3] = False
    with pytest.raises(ValueError, match="membership"):
        study.audit(groups, sp, lengths, selected)


def test_both_sides_of_distance_boundary():
    g = np.array([3, 3, 3, 3, 0])
    sp = np.array([0, 1, 0, 1, 2])
    lengths = np.array([4, 6, 5, 5, 5])
    selected, *_ = study.masks(g, sp, lengths)
    assert np.flatnonzero(selected["original"]).tolist() == [0, 2, 3]
    assert np.flatnonzero(selected["opposite"]).tolist() == [1, 2, 3]
    assert np.flatnonzero(selected["interior"]).tolist() == [2, 3]
    assert np.flatnonzero(selected["inclusive"]).tolist() == [0, 1, 2, 3]


def test_label_change_only_breaks_relevant_ties():
    gen = np.random.default_rng(189003)
    for n in (1, 7, 32, 128):
        for _ in range(20):
            g = gen.integers(0, max(1, n//6), size=n)
            sp = np.arange(n) % 5
            lengths = gen.integers(1, 6, size=n)
            a = study.masks(g, sp, lengths)[0]
            study.audit(g, sp, lengths, a)
            order = gen.permutation(n)
            b = study.masks(g[order], sp[order], lengths[order])[0]
            for key in ("inclusive", "interior", "all"):
                np.testing.assert_array_equal(a[key][order], b[key])
            backward = study.masks(g[::-1], sp[::-1], lengths[::-1])[0]
            np.testing.assert_array_equal(a["opposite"][::-1], backward["original"])


def test_one_target_per_query_and_missing_species():
    g = np.r_[np.arange(67), 0, 65]
    sp = np.r_[np.arange(67), 64, 65]
    selected, bits, *_ = study.masks(g, sp, np.ones(len(g), np.int32))

    def check(q, t):
        study.check_scores(np.array(q), np.array(t), np.ones(len(q)), selected["all"], g, sp, bits)

    check([0, 0], [65, 66])
    for q, t in (([0, 0], [65, 68]), ([0], [64]), ([3], [0]), ([0], [69])):
        with pytest.raises(ValueError):
            check(q, t)
