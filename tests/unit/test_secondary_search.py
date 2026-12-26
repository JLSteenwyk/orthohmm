"""Independent diagonal-seed checks and full-database score calibration."""
from collections import defaultdict
from dataclasses import replace

import numpy as np
import pytest

from orthohmm.search import engine, prefilter, secondary
from orthohmm.search.sequences import SpeciesSequences


def batch(seqs):
    lengths = np.asarray([len(s) for s in seqs], dtype=np.int32)
    return SpeciesSequences(
        "sample", [str(i) for i in range(len(seqs))],
        np.asarray([x for seq in seqs for x in seq], dtype=np.uint8),
        np.cumsum(lengths, dtype=np.int64) - lengths, lengths,
    )


@pytest.mark.parametrize("selection", [[], [1], [2, 1, 0, 2], [1, 3, 3, 0]])
def test_gather_preserves_order_and_owns_storage(selection):
    sequences = [[3, 22], [], [9, 7, 11], [2] * 513]
    db = batch(sequences)
    db.flat_sequences.flags.writeable = False
    indices = np.asarray(selection, dtype=np.int32)
    result = secondary._gather(
        db.flat_sequences, db.offsets[indices], db.lengths[indices]
    )
    expected = [residue for index in selection for residue in sequences[index]]
    np.testing.assert_array_equal(result, np.asarray(expected, dtype=np.uint8))
    assert result.dtype == np.uint8 and result.flags.writeable
    assert result.flags.c_contiguous and not np.shares_memory(result, db.flat_sequences)


def words(seq, size):
    for pos in range(len(seq) - size + 1):
        kmer = tuple(seq[pos:pos+size])
        if max(kmer) < 20:
            yield pos, kmer


def reference(queries, targets, size=5, max_occurrences=64):
    postings = defaultdict(list)
    for j, seq in enumerate(targets):
        for offset, word in words(seq, size):
            postings[word].append((j, offset))
    result = []
    for seq in queries:
        matches = defaultdict(dict)
        for offset, word in words(seq, size):
            if len(postings[word]) <= max_occurrences:
                for j, k in postings[word]:
                    matches[j].setdefault(offset, k)
        candidates = []
        for j, hits in matches.items():
            pos = list(hits.items())
            support = sum(d > b and abs((c - a) - (d - b)) <= 8
                          for (a, b), (c, d) in zip(pos, pos[1:]))
            if support:
                score = (4 * support + len(pos))**2 / (len(targets[j]) + 40)
                candidates.append((-score, j))
        result.append(min(candidates)[1] if candidates else -1)
    return result


def test_positional_search_matches_reference_with_ties_and_repeats(monkeypatch):
    rng = np.random.default_rng(41001)
    targets = [rng.integers(0, 5, length).tolist() for length in range(5, 85, 3)]
    targets += [targets[2], [0] * 70, [6, 7, 8, 9, 10, 11]]
    queries = targets + [[], [21]*32, [1]*5, [0]*24, [6, 7, 8, 9, 10, 11],
                         targets[1] + [20] + targets[5], targets[4][::-1]]
    queries = queries * 5
    q, t = batch(queries), batch(targets)
    expected = reference(queries, targets)
    assert expected[2] == 2 and expected[-3] == len(targets)-1 and expected[-4] == -1
    for threads in (1, 2):
        assert secondary.coherent_targets(q, t, threads).tolist() == expected
    monkeypatch.setattr(prefilter, "_load_c_prefilter", lambda: (None, False))
    assert secondary.coherent_targets(q, t, 1).tolist() == expected


def test_missing_taxon_uses_full_database_and_original_indices(monkeypatch):
    seq = list(range(20)) * 5
    other = seq[::-1]
    raw = batch([seq, [22]*23, other, [4]*15])
    q = replace(raw, ids=["a", "b", "c"], offsets=raw.offsets[[2, 1, 0]],
                lengths=raw.lengths[[2, 1, 0]])
    t = batch([seq, other, seq, [22]*109])
    monkeypatch.setattr(engine, "is_cuda_available", lambda: False)
    control = engine.search_species_pair_indexed(
        batch([other, [22]*23, seq]), t, "BLOSUM62", n_threads=1, max_candidates_per_query=4,
    )
    assert len(control.scores) >= 2
    monkeypatch.setattr(engine, "_BLOCK_RESIDUES", 20)
    result = secondary.search_missing(q, t, "BLOSUM62", 2)
    assert result.candidate_count == 2
    assert result.query_indices.tolist() == [0, 2]
    assert result.target_indices.tolist() == [1, 0]
    for i, (x, y) in enumerate(zip(result.query_indices, result.target_indices)):
        j, = np.flatnonzero((control.query_indices == x) & (control.target_indices == y))
        assert result.scores[i] == control.scores[j]
        assert result.evalues[i] == control.evalues[j]


def test_reduced_nomination_uses_full_residues_for_hmm_and_portable_fallback(monkeypatch):
    rng = np.random.default_rng(487)
    family = rng.integers(0, 20, 130).tolist()
    family[0:8] = [2, 3] * 4
    homolog = [3 if x == 2 else 2 if x == 3 else x for x in family]
    targets = [family, family, [0] * 40] + [rng.integers(0, 20, k).tolist() for k in range(5, 72)]
    queries = [homolog, [], [20] * 12, [0] * 40, family[:6]] + targets[3:]

    def reduce_symbols(records):
        return [[int(prefilter.REDUCED_ALPHA[v]) if v < 20 else 20 for v in record] for record in records]

    expected = reference(reduce_symbols(queries), reduce_symbols(targets), 6, 32)
    assert expected[:5] == [0, -1, -1, -1, -1]
    q, t = batch(queries), batch(targets)
    codes = prefilter._remap_flat(q.flat_sequences, prefilter.REDUCED_ALPHA, len(q.flat_sequences))
    with pytest.raises(ValueError, match="reduced sequence"):
        secondary.coherent_targets(q, t, 1, reduced_codes=codes[:-1])
    for cpu in (1, 2):
        assert secondary.coherent_targets(q, t, cpu, reduced_codes=codes).tolist() == expected
    result = secondary.search_missing(q, t, "BLOSUM62", 2, reduced_codes=codes)
    control = secondary.search_missing(batch([homolog]), t, "BLOSUM62", 1)
    assert result.target_indices[0] == 0 and result.query_indices[0] == 0
    assert result.scores[0] == control.scores[0]
    assert result.evalues[0] == control.evalues[0]
    monkeypatch.setattr(prefilter, "_load_c_prefilter", lambda: (None, False))
    assert secondary.coherent_targets(q, t, 1, reduced_codes=codes).tolist() == expected


def test_saturated_index_exactly_retains_rare_word_positions():
    # Include both sides of the cap, counters that would wrap a byte,
    # ambiguous residues, and adjacent sequences with partial words.
    t = batch([[0]*37, [1]*38, [2]*270, [3]*5, [3]*5, [3, 3, 20, 2, 3, 4, 0, 1, 0, 2]])
    offsets, records = secondary._limited_index(t.flat_sequences, t.offsets, t.lengths)
    x, y, freq = prefilter.build_kmer_index(t.flat_sequences, t.offsets, t.lengths, k=6)
    np.testing.assert_array_equal(np.diff(offsets), np.where(freq <= 32, freq, 0))
    assert offsets[1] == 32
    assert offsets[-1] == 34
    np.testing.assert_array_equal(records, y[np.repeat(freq <= 32, np.diff(x))])


def test_empty_short_and_invalid_inputs():
    empty, short, protein = batch([]), batch([[1]*5]), batch([list(range(10))])
    for q, t in ((empty, protein), (protein, empty), (short, protein), (protein, short)):
        assert not secondary.search_missing(q, t, "BLOSUM62", 1).candidate_count
    for n in (0, -1, True, 1.5, 2**32):
        with pytest.raises(ValueError, match="thread count"):
            secondary.coherent_targets(protein, protein, n)
    for invalid in (replace(protein, offsets=np.array([1], np.int64)),
                    replace(protein, lengths=np.array([-1], np.int32)),
                    replace(protein, offsets=np.array([2**63-1], np.int64)),
                    replace(protein, lengths=protein.lengths.astype(np.int64)),
                    replace(protein, ids=[])):
        with pytest.raises(ValueError):
            secondary.coherent_targets(invalid, protein, 1)
        with pytest.raises(ValueError):
            secondary.coherent_targets(protein, invalid, 1)


def test_native_allocation_error_is_not_reported_as_an_empty_search(monkeypatch):
    protein = batch([list(range(10))])

    class Failure:
        @staticmethod
        def coherent_targets_c(*args):
            return 1
    monkeypatch.setattr(prefilter, "_load_c_prefilter", lambda: (Failure(), True))
    with pytest.raises(MemoryError):
        secondary.coherent_targets(protein, protein, 1)
