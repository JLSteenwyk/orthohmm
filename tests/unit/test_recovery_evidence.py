"""Sparse hit ranking retains score, tie, competitor and species semantics."""

from collections import defaultdict

import numpy as np
import pytest

from orthohmm.recovery_evidence import leaders, collect
from orthohmm import recovery_evidence as evidence


@pytest.mark.parametrize("width", [1, 3, 12, 67])
def test_compact_and_sparse_match_including_copy_evidence(width, monkeypatch):
    rng = np.random.default_rng(1311 + width)
    n = 256
    sp = rng.integers(0, width, n, dtype=np.int32)
    score = rng.integers(0, 8, size=(n, n)).astype(float)
    x, y = rng.integers(0, n, size=(2, 5000), dtype=np.int32)
    groups = np.arange(n, dtype=np.int32)
    previous = groups.copy()
    previous[:128] = 0
    masks = np.zeros((n, (width + 63) // 64), np.uint64)
    masks[groups, sp // 64] = np.uint64(1) << (sp % 64).astype(np.uint64)
    hits = (x, y, score[x, y])
    extra = (y[::3], x[::3], score[y[::3], x[::3]])
    assert evidence._compact(sp)

    def products():
        rank = leaders(sp, hits, extra)
        links, copies = collect(sp, rank, groups, previous, np.bincount(groups), masks)
        return (*rank, *links, *copies)

    small = products()
    monkeypatch.setattr(evidence, "_compact", lambda _: False)
    for a, b in zip(small, products(), strict=True):
        assert a.dtype == b.dtype and np.array_equal(a, b)


def test_compact_bounds():
    assert not evidence._compact(np.arange(129, dtype=np.int32))
    assert not evidence._compact(np.full(65537, 31, dtype=np.int32))
    assert evidence._compact(np.full(65536, 31, dtype=np.int32))
    assert not evidence._compact(np.array([], dtype=np.int32))


def sparse_oracle(sp, table, *batches):
    by_species = defaultdict(dict)
    for x, y, w in batches:
        for a, b, s in zip(x, y, w, strict=True):
            if a != b and s > 0:
                by_species[a, sp[b]][b] = s
    assert table.offsets[0] == 0
    assert table.offsets[-1] == len(by_species)
    for i in range(len(sp)):
        row = [(s, hits) for (q, s), hits in sorted(by_species.items()) if q == i]
        assert table.offsets[i+1] - table.offsets[i] == len(row)
        for k, (tax, hits) in enumerate(row, table.offsets[i]):
            top = sorted(hits, key=hits.get, reverse=True)
            assert sp[table.target[k]] == tax
            assert table.target[k] == top[0]
            assert table.score[k] == hits[top[0]]
            assert table.runner_up[k] == (hits[top[1]] if len(top) > 1 else 0.)


def test_matches_dense_reference_unsorted_hits_repeat_winners():
    rng = np.random.default_rng(84151)
    species = rng.integers(0, 75, 150, dtype=np.int32)
    scores = rng.integers(-1, 5, (150, 150)).astype(float)
    x, y = rng.integers(0, 150, (2, 2500), dtype=np.int32)
    hits = x, y, scores[x, y]
    supplemental = x[::7].astype(np.int64), y[::7], scores[x[::7], y[::7]]
    sparse_oracle(species, leaders(species, hits), hits)
    sparse_oracle(species, leaders(species, hits, supplemental), hits, supplemental)
    for part in hits:
        part.flags.writeable = False
    sparse_oracle(species, leaders(species, hits, supplemental), hits, supplemental)


def test_ties_and_unobserved_queries():
    hit = ([0, 0, 1], [2, 1, 1], [3., 3., 9.])
    second = ([0, 0, 3], [2, 4, 1], [3., 2., 4.])
    sp = [0, 1, 1, 2, 2]
    values = leaders(sp, hit, second)
    assert values.offsets.tolist() == [0, 2, 2, 2, 3, 3]
    assert values.target.tolist() == [2, 4, 1]
    assert values.runner_up.tolist() == [3., 0., 0.]
    assert leaders([], ([], [], [])).offsets.tolist() == [0]
    for n in (0, 1, 20):
        row = leaders(np.arange(n), ([], [], []))
        assert row.offsets.tolist() == [0] * (n + 1)


@pytest.mark.parametrize("compact", [True, False])
def test_sparse_errors(monkeypatch, compact):
    monkeypatch.setattr(evidence, "_compact", lambda _: compact)
    for hits in (([0], [], []), ([0], [2], [1.]), ([-1], [0], [1.]),
                 ([0], [-1], [1.]), ([1], [0], [np.nan]), ([1.1], [1], [3.])):
        with pytest.raises(ValueError):
            leaders([0, 1], hits)
    with pytest.raises(ValueError, match="species"):
        leaders([-1], ([], [], []))
    with pytest.raises(ValueError, match="Inconsistent"):
        leaders([0, 1], ([1], [0], [3.]), ([1], [0], [4.]))


@pytest.mark.parametrize("compact", [True, False])
@pytest.mark.parametrize("later", [1.125, 2., 3.])
@pytest.mark.parametrize("together", [False, True])
def test_repeat_must_agree_even_if_it_did_not_win(monkeypatch, compact, later, together):
    monkeypatch.setattr(evidence, "_compact", lambda _: compact)
    # A change in the losing hit can affect the margin or even the winner.
    first = ([0, 0], [1, 2], [2., 1.])
    second = ([0], [2], [later])
    if together:
        first = tuple(a + b for a, b in zip(first, second))
        second = None
    with pytest.raises(ValueError, match="Inconsistent score for repeated HMM hit"):
        leaders([0, 1, 1], first, second)


@pytest.mark.parametrize("compact", [True, False])
def test_only_positive_nonself_directed_hits_compete(monkeypatch, compact):
    monkeypatch.setattr(evidence, "_compact", lambda _: compact)
    sp = [0, 1, 1, 1, 0]
    first = ([0, 0, 0, 0, 0, 2, 4], [1, 2, 3, 0, 2, 0, 2], [4., 4., 1., 7., 0., 1., 3.])
    second = ([0, 0, 0, 0, 4], [2, 3, 0, 1, 3], [4., 1., 6., -2., 2.])
    rank = leaders(sp, first, second)
    sparse_oracle(sp, rank, first, second)
    assert rank.target.tolist() == [1, 0, 2]
    assert rank.runner_up.tolist() == [4., 0., 2.]
    # Not even a third-place target can receive two different scores.
    second[2][1] = np.nextafter(1., 2.)
    with pytest.raises(ValueError, match="Inconsistent"):
        leaders(sp, first, second)


def test_compact_pair_keys_can_span_more_than_32_bits():
    n = 70000
    # These are different hits even though q * n + t agrees modulo 2**32.
    q, t = divmod(2**32 + 1, n)
    sp = np.zeros(n, np.int32)
    sp[t] = sp[1] = 1
    assert evidence._compact(sp)
    result = leaders(sp, ([q, 0], [t, 1], [3., 2.]))
    assert result.target.tolist() == [1, t]
    assert result.score.tolist() == [2., 3.]
    with pytest.raises(ValueError, match="Inconsistent"):
        leaders(sp, ([q, 0, q], [t, 1, t], [3., 2., 2.]))


@pytest.mark.parametrize("n", [2**20 - 1, 2**20, 2**20 + 1])
def test_compact_check_includes_last_score_at_large_indices(n):
    from orthohmm.compact_recovery import _check_scores

    query = np.array([n - 1, n - 1, 0, n - 2, n - 1], np.int32)
    target = np.array([n - 2, 0, 1, n - 1, n - 2], np.int32)
    scores = np.array([1., 9., 4., 2., 1.])
    for values in (query, target, scores):
        values.flags.writeable = False
    _check_scores(n, query, target, scores)
    altered = scores.copy()
    altered[-1] = np.nextafter(1., 0.)
    with pytest.raises(ValueError, match="Inconsistent"):
        _check_scores(n, query, target, altered)


@pytest.mark.parametrize("dtype", [np.int32, np.int64])
def test_sparse_repeats_keep_original_offsets_across_ignored_rows(dtype):
    sp = np.array([0, 1, 2, 2], dtype=np.int32)
    first = ([1, 0, 1, 1], [1, 2, 0, 2], [8., 9., 0., 2.])
    # The repeat of 1 -> 3 occurs only in the second batch. The
    # previously seen 0 -> 2 and the skipped entries are not repeats.
    second = ([1, 1, 1, 1], [3, 1, 2, 3], [1., 7., 2., 1.])

    def rank():
        tables = tuple(evidence._index(len(sp), h, dtype) for h in (first, second))
        return evidence._leaders(sp, tables)

    actual = rank()
    assert actual.target.tolist() == [2, 2]
    assert actual.runner_up.tolist() == [0., 1.]
    second[2][-1] = np.nextafter(1., 0.)
    with pytest.raises(ValueError, match="Inconsistent"):
        rank()


def test_distinguish_complete_families_and_isolated_copies():
    # 0 and 1 were separated, 2 is their common witness, 3 and 4 disagree.
    # 5 and 6 are singletons with no such prior family. 7 is a rival.
    sp = np.array([0, 1, 2, 3, 3, 4, 5, 5], dtype=np.int32)
    groups = np.arange(len(sp), dtype=np.int32)
    previous = np.array([0, 0, 1, 2, 3, 4, 5, 6])
    masks = np.left_shift(np.uint64(1), sp.astype(np.uint64))[:, None]
    hits = ([0, 1, 0, 1, 0, 1, 5, 5, 6, 7],
            [1, 0, 2, 2, 3, 4, 6, 7, 5, 6],
            [4., 3., 3., 4., 5., 6., 8., 6., 6., 4.])
    links, (x, y, weight) = collect(sp, leaders(sp, hits), groups, previous,
                                    np.bincount(groups), masks)
    assert x.tolist() == [0] and y.tolist() == [1]
    assert weight.tolist() == [[3., 1., 1., 1., 1.]]
    assert links.left.tolist() == [5] and links.right.tolist() == [6]
    assert links.reciprocal.tolist() == [True]
    assert links.gap[0] == .25 and links.score[0] == 6.


def test_reverse_absence_is_not_reverse_disagreement():
    groups = np.arange(4, dtype=np.int32)
    sp = np.array([0, 1, 0, 2], dtype=np.int32)
    masks = np.left_shift(np.uint64(1), sp.astype(np.uint64))[:, None]
    hits = ([0, 1, 3], [1, 2, 1], [4., 2., 3.])
    links, _ = collect(sp, leaders(sp, hits), groups, groups, np.bincount(groups), masks)
    assert list(zip(links.left, links.right)) == [(1, 2), (3, 1)]
    assert not links.reciprocal.any()
