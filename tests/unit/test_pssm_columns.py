"""Check unweighted block scoring against scalar unit-weight scoring."""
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
    expected = compute_pssm(msa, matrix, bg, sequence_weights=np.ones(len(msa)), **kw)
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
