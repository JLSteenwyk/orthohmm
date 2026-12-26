"""Calibration and ranking across unequal proteomes under query profile reuse."""
import numpy as np
import pytest

from orthohmm.search import engine, evalue, missing_taxa as mt, prefilter, secondary
from orthohmm.search.sequences import SequenceStore, SpeciesSequences


def sample(name, seqs):
    lengths = np.array([len(s) for s in seqs], np.int32)
    return SpeciesSequences(name, [name + str(i) for i in range(len(seqs))],
                            np.concatenate(seqs) if seqs else np.empty(0, np.uint8),
                            np.cumsum(lengths, dtype=np.int64) - lengths, lengths)


def test_multi_evalue_exact():
    raw = np.array([161, 0, 96, -1, 100, 5, 128, 50, 143, 85000], np.int32)
    targets = np.arange(len(raw), dtype=np.int32) % 3
    sizes = np.array([2351, 123, 12345172343], np.int64)
    lengths = np.arange(100, 100 + len(raw), dtype=np.int32)
    calculated = evalue.multiple_database_evalues(raw, lengths, targets, sizes, .267, .041)
    for i, size in enumerate(sizes):
        use = targets == i
        expected = evalue.batch_estimate_evalues(raw[use], lengths[use], size, .267, .041)
        np.testing.assert_array_equal(calculated[use], expected)


@pytest.mark.parametrize("fallback", [True, False])
@pytest.mark.parametrize("bound,threads", [(1, 1), (100, 2)])
def test_same_hits_sequential_and_batch(monkeypatch, fallback, bound, threads):
    if fallback:
        monkeypatch.setattr(engine, "is_c_available", lambda: False)
        monkeypatch.setattr(prefilter, "_load_c_prefilter", lambda: (None, False))
    monkeypatch.setattr(mt, "_MAX_PROPOSALS", bound)
    rng = np.random.default_rng(77176)
    one, two = [rng.integers(0, 20, k, dtype=np.uint8) for k in (167, 142)]
    query = sample("a", [one, two])
    b = sample("b", [two, one, two])
    c = sample("c", [two, two[:98], one, two, one])
    store = SequenceStore({"b": b, "e": sample("e", []), "a": query, "c": c})
    ids = {gene: i for i, gene in enumerate(query.ids + c.ids + b.ids)}
    sp = np.array([0] * 2 + [2] * 5 + [1] * 3, np.int32)
    genes = np.array([0, 1], np.int32)
    masks = np.array([[1], [3]], np.uint64)
    (q, t, scores), count = mt.search(store, ids, sp, genes, masks, "BLOSUM62", 1e-4, threads)
    assert count == 3
    codes = prefilter._remap_flat(query.flat_sequences, prefilter.REDUCED_ALPHA, len(query.flat_sequences))
    expected = []
    for target in (b, c):
        h = secondary.search_missing(query, target, "BLOSUM62", 1, reduced_codes=codes)
        for i, j, e, s in zip(h.query_indices, h.target_indices, h.evalues, h.scores):
            if e < 1e-4 and not (i == 1 and target is b):
                expected.append((i, ids[target.ids[j]], s))
    assert len(expected) == 3
    assert sorted(zip(q, t, scores)) == sorted(expected)
    assert mt.search(store, ids, sp, genes[:0], masks[:0], "BLOSUM62", 1e-4, threads)[1] == 0


def test_mismatched_database_rejected():
    seq = np.arange(15, dtype=np.uint8)
    batch = sample("a", [seq, seq])
    sp = np.array([0, 1])
    ids = {"a0": 0, "a1": 1}
    with pytest.raises(ValueError, match="proteome"):
        mt._database(SequenceStore({"a": batch}), ids, sp)
    with pytest.raises(ValueError, match="identifiers"):
        mt._database(SequenceStore({"a": batch}), ids, np.array([1, 1, 0]))
    with pytest.raises(ValueError, match="Empty"):
        mt._database(SequenceStore({}), ids, sp)
