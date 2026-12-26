"""Check block scoring against scalar weighted scoring."""
import numpy as np
import pytest

from orthohmm.search.matrices import MATRICES, get_background_freqs
from orthohmm.search.msa_profile import compute_pssm, encode_alignment


def test_alignment_bytes_preserve_unknowns_and_row_padding():
    rows = encode_alignment(["Ac-?.x", "aC\u03a9"])
    assert rows.dtype == np.int8
    np.testing.assert_array_equal(rows, [[0, 1, 20, 20, 20, 20]] * 2)
    with pytest.raises(IndexError):
        encode_alignment(["AA", "AAA"])


def compare(msa, name="BLOSUM62", **kw):
    matrix = MATRICES[name]
    bg = get_background_freqs(name)
    expected = compute_pssm(msa.astype(np.int16), matrix, bg, sequence_weights=np.ones(len(msa)), **kw)
    actual = compute_pssm(msa, matrix, bg, **kw)
    for x, y in zip(actual, expected):
        assert x.dtype == y.dtype
        np.testing.assert_array_equal(x, y)
    return actual


@pytest.mark.parametrize("name", sorted(MATRICES))
def test_columns_all_matrices(name):
    rng = np.random.default_rng(321)
    msa = rng.integers(0, 21, (17, 80), dtype=np.int8)
    msa[:9, :4] = 20
    msa[:8, 4:8] = 20
    compare(msa[:, ::-1], name)


@pytest.mark.parametrize("alpha", [0, 1.75, 5])
def test_empty_columns_and_consensus_ties(alpha):
    msa = np.array([[0, 1, 20, 0, 20], [1, 0, 20, 20, 2]], dtype=np.int8)
    _, mask, consensus = compare(msa, pseudocount_weight=alpha, gap_fraction_threshold=1.1)
    assert mask.all()
    assert consensus[0] == consensus[1]
    if not alpha:
        assert consensus[0] == 0
    _, mask, _ = compare(msa, pseudocount_weight=alpha)
    assert mask.tolist() == [True, True, False, False, False]


def test_noncontiguous_retained_columns_span_multiple_blocks():
    rng = np.random.default_rng(82)
    msa = rng.integers(0, 20, (6, 2300), dtype=np.int8)
    msa[:3, ::12] = 20
    pssm, mask, consensus = compare(msa)
    assert len(pssm) == mask.sum() == len(consensus) > 2048


@pytest.mark.parametrize("n, length", [(2, 1025), (8, 61), (17, 121), (200, 136), (201, 9)])
@pytest.mark.parametrize("alpha", [0, 5.0])
def test_weighted_columns_exact_for_ambiguous_and_uneven_counts(n, length, alpha):
    rng = np.random.default_rng(n)
    msa = rng.integers(0, 21, (n, length), dtype=np.int8)
    msa[:, 1::2] %= 2
    msa[:, 2::5] = 20
    msa[0, 2::10] = 0
    msa[1::2, ::19] = -1
    msa = msa[::-1, ::-1]
    w = 2.0 ** rng.integers(-18, 9, n) * rng.random(n)
    w[0] = 0.0
    matrix = MATRICES["BLOSUM62"]
    bg = get_background_freqs("BLOSUM62")
    kw = dict(sequence_weights=w, pseudocount_weight=alpha, gap_fraction_threshold=1.1)
    expected = compute_pssm(msa.astype(np.int16), matrix, bg, **kw)
    actual = compute_pssm(msa, matrix, bg, **kw)
    for result, reference in zip(actual, expected):
        np.testing.assert_array_equal(result, reference)


def test_weighted_reduction_respects_near_tied_consensus():
    # A sequential weighted histogram loses some small contributions.
    tiny = np.full(15, np.finfo(float).eps / 3)
    weights = np.r_[1.0, tiny, 1.0 + np.finfo(float).eps]
    msa = np.zeros((len(weights), 3), dtype=np.int8)
    msa[-1] = 1
    msa[:-1, 1] = 2
    msa[:, 2] = 20
    args = (MATRICES["BLOSUM62"], get_background_freqs("BLOSUM62"), 0, 1.1, weights)
    expected = compute_pssm(msa.astype(np.int16), *args)
    actual = compute_pssm(msa, *args)
    for result, reference in zip(actual, expected):
        np.testing.assert_array_equal(result, reference)


@pytest.mark.parametrize("n", [1, 3, 199, 200, 201])
def test_histogram_skips_unknowns_without_counting_neighbor_columns(n):
    rng = np.random.default_rng(411)
    msa = rng.integers(0, 21, size=(n, 51), dtype=np.int8)
    msa[:, ::5] = 20
    msa[::2, 1::3] = -1
    msa[1::2, 1::3] = 127
    compare(msa[::-1, ::-1], gap_fraction_threshold=1.1)


def test_substitution_prior_tracks_matrix_and_background_changes():
    matrix = MATRICES["BLOSUM62"].copy()
    bg = get_background_freqs("BLOSUM62")
    msa = encode_alignment(["ACDE", "ACGE", "ACDF"])

    def calculate():
        result = compute_pssm(msa, matrix, bg)
        # Exercise the generic, uncached path with the same values.
        expected = compute_pssm(msa, matrix.astype(np.int32), bg)
        for actual, reference in zip(result, expected):
            np.testing.assert_array_equal(actual, reference)
        return result[0]

    initial = calculate()
    matrix[0, 3] = 21
    updated = calculate()
    assert not np.array_equal(initial, updated)
    bg[[1, 3]] = bg[[3, 1]]
    assert not np.array_equal(updated, calculate())
