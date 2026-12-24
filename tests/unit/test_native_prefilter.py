"""Verify individual extension scores even when a ranking would be unchanged."""
import ctypes
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from orthohmm.search import engine, prefilter
from orthohmm.search.sequences import SpeciesSequences


@pytest.fixture(scope="module", params=["portable", "native", "no_avx512"])
def compiled(tmp_path_factory, request):
    compiler = shutil.which("gcc")
    if sys.platform != "linux" or compiler is None:
        pytest.skip("Native regression requires Linux GCC/OpenMP")
    directory = Path(prefilter.__file__).parent / "csrc"
    output = tmp_path_factory.mktemp("extension") / "csrc" / "kmer_prefilter.so"
    output.parent.mkdir()
    wrapper = """
    #include <stdlib.h>
    static int fail_after = -1;
    void fail_workspace(int n) { fail_after = n; }
    static int fail(void) {
        if (fail_after < 0) return 0;
        return fail_after-- == 0;
    }
    #define calloc(n, s) (fail() ? NULL : calloc(n, s))
    #define malloc(n) (fail() ? NULL : malloc(n))
    #include "kmer_prefilter.c"
    int32_t score(uint8_t *q, int32_t nq, uint8_t *t, int32_t nt, int8_t *m) {
        int8_t scores[SCORE_BYTES];
        prepare_scores(scores, m);
        return ungapped_extend_3diag(q, nq, t, nt, scores);
    }
    """
    flags = ["-march=native"] if request.param == "native" else []
    if request.param == "no_avx512":
        if platform.machine() != "x86_64":
            pytest.skip("AVX2 comparison requires an x86 host")
        # Keep the host's capabilities but exercise the AVX2 fallback
        # even on systems that normally select the wider kernel.
        flags = ["-march=native", "-mno-avx512f"]
    subprocess.run([compiler, "-O3", *flags, "-shared", "-fPIC", "-fopenmp", "-I", str(directory),
                    "-x", "c", "-", "-o", str(output)], input=wrapper, text=True, check=True)
    return output


@pytest.fixture(scope="module")
def extension(compiled):
    score = ctypes.CDLL(str(compiled)).score
    score.argtypes = [ctypes.c_void_p, ctypes.c_int32, ctypes.c_void_p,
                      ctypes.c_int32, ctypes.c_void_p]
    score.restype = ctypes.c_int32
    return score


@pytest.fixture
def native_filter(monkeypatch, compiled):
    monkeypatch.setattr(prefilter, "__file__", str(compiled.parents[1] / "prefilter.py"))
    monkeypatch.setattr(prefilter, "_c_pf_lib", None)
    monkeypatch.setattr(prefilter, "_c_pf_available", None)


@pytest.mark.parametrize("n", [65536, 65537])
def test_short_index_capacity(native_filter, n):
    offsets = np.zeros(n, dtype=np.int64)
    lengths = np.zeros(n, dtype=np.int32)
    lengths[-1] = 6
    data = np.zeros(6, dtype=np.uint8)
    indexed = prefilter.build_kmer_index(data, offsets, lengths, k=1, alpha_size=2,
                                          target_only=True)
    assert indexed[1].dtype == (np.uint16 if n == 65536 else np.int64)
    ids, _ = prefilter._prefilter_c(data, offsets[-1:], lengths[-1:], 1, 2, *indexed,
                                   100, n, 1, 1, 6, 2, n_threads=1)
    assert ids.tolist() == [n-1]


@pytest.mark.parametrize("extension", [False, True])
def test_native_compact_index_matches_positions(native_filter, extension):
    rng = np.random.default_rng(9829)
    sizes = np.full(37, 171, dtype=np.int32)
    data = rng.integers(0, 7, size=int(sizes.sum()), dtype=np.uint8)
    data[:300] = 0
    species = SpeciesSequences("input", list(map(str, range(37))), data,
                               np.cumsum(sizes, dtype=np.int64)-sizes, sizes)
    full = prefilter.prepare_kmer_index(species, k=3)
    compact = prefilter.prepare_kmer_index(species, k=3, target_only=True)
    assert compact.kmer_entries.nbytes * 4 == full.kmer_entries.nbytes
    np.testing.assert_array_equal(compact.kmer_entries, full.kmer_entries >> 32)
    kwargs = dict(k=3, max_candidates_per_query=10, min_total_hits=2,
                  sub_matrix=rng.integers(-8, 7, (20, 20), dtype=np.int8) if extension else None)
    reference = prefilter.prefilter_candidates(species, species, **kwargs, n_threads=1, prepared_index=full)
    actual = prefilter.prefilter_candidates(species, species, **kwargs, n_threads=4, prepared_index=compact)
    for a, b in zip(reference, actual):
        np.testing.assert_array_equal(a, b)


def test_compact_index_is_rebuilt_for_missing_native_backend(native_filter, monkeypatch):
    data = np.zeros(24, dtype=np.uint8)
    species = SpeciesSequences("input", ["a", "b"], data, np.array([0,12], dtype=np.int64),
                               np.array([12,12], dtype=np.int32))
    compact = prefilter.prepare_kmer_index(species, k=3, target_only=True)
    assert compact.kmer_entries.dtype == np.uint16
    monkeypatch.setattr(prefilter, "_load_c_prefilter", lambda: (None, False))
    assert prefilter.prepare_kmer_index(species, k=3, target_only=True).kmer_entries.dtype == np.int64
    def fallback(*args):
        assert args[6].dtype == np.int64
        return "legacy"
    monkeypatch.setattr(prefilter, "batch_prefilter", fallback)
    assert prefilter.prefilter_candidates(species, species, k=3, prepared_index=compact) == "legacy"


def test_position_dependent_probe_and_legacy_library(native_filter, monkeypatch):
    data = np.tile(np.arange(12, dtype=np.uint8), 2)
    species = SpeciesSequences("input", ["a", "b"], data, np.array([0, 12], dtype=np.int64),
                               np.array([12, 12], dtype=np.int32))
    compact = prefilter.prepare_kmer_index(species, k=3, target_only=True)
    assert compact.kmer_entries.dtype == np.uint16
    probe_args = (species, species, 3, 1, True)
    expected_probe = engine._adaptive_max_candidates(*probe_args)
    assert engine._adaptive_max_candidates(*probe_args, prepared_index=compact) == expected_probe
    expected = prefilter.prefilter_candidates(species, species, k=3, prepared_index=compact)
    lib, _ = prefilter._load_c_prefilter()
    old = SimpleNamespace(batch_prefilter_c=lib.batch_prefilter_c,
                          prefilter_set_num_threads=lib.prefilter_set_num_threads)
    monkeypatch.setattr(prefilter, "_load_c_prefilter", lambda: (old, True))
    assert prefilter.prepare_kmer_index(species, k=3, target_only=True).kmer_entries.dtype == np.int64
    actual = prefilter.prefilter_candidates(species, species, k=3, prepared_index=compact)
    for a, b in zip(expected, actual):
        np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("allocation", [0, 1, 2])
def test_workspace_failure_is_not_an_empty_candidate_list(native_filter, allocation):
    data = np.zeros(8, dtype=np.uint8)
    lengths = np.array([4, 4], dtype=np.int32)
    offsets = np.array([0, 4], dtype=np.int64)
    index = prefilter.build_kmer_index(data, offsets, lengths, k=1, alpha_size=2)
    lib, available = prefilter._load_c_prefilter()
    assert available
    lib.fail_workspace.restype = None
    lib.fail_workspace(allocation)
    try:
        with pytest.raises(MemoryError, match="candidate workspace"):
            prefilter._prefilter_c(
                data, offsets[:1], lengths[:1], 1, 2, *index, 100, 2, 1, 1, 6, 1,
                phase_a_topk=1, n_threads=1, query_flat_original=data,
                target_flat_original=data, target_offsets_original=offsets,
                target_lengths_original=lengths, sub_matrix=np.ones((20, 20), dtype=np.int8))
    finally:
        lib.fail_workspace(-1)


@pytest.mark.parametrize("threads", [1, 4])
def test_tied_shortlist_and_extension_order(native_filter, threads):
    lengths = np.full(24, 10, dtype=np.int32)
    offsets = np.arange(len(lengths), dtype=np.int64) * 10
    data = np.zeros(240, dtype=np.uint8)
    index = prefilter.build_kmer_index(data, offsets, lengths, k=2, alpha_size=2)
    ids, pointers = prefilter._prefilter_c(
        data, offsets, lengths, 2, 2, *index, 1000, len(lengths), 1, 1, 6, 3,
        phase_a_topk=5, n_threads=threads, query_flat_original=data,
        target_flat_original=data, target_offsets_original=offsets, target_lengths_original=lengths,
        sub_matrix=np.ones((20, 20), dtype=np.int8))
    np.testing.assert_array_equal(ids, np.tile([0, 1, 2], len(lengths)))
    np.testing.assert_array_equal(pointers, 3 * np.arange(len(lengths) + 1))


@pytest.mark.parametrize("topk, cap", [(1, 1), (4, 3), (15, 4), (32, 33), (60, 1), (60, 70)])
def test_bounded_selection_matches_full_sort(native_filter, topk, cap):
    rng = np.random.default_rng(2212)
    queries = [np.zeros(201, np.uint8), np.full(8, 20, np.uint8)]
    queries.extend(rng.integers(0, 5, n, dtype=np.uint8) for n in (1, 4, 9, 14, 35))
    # Both first targets saturate their counts with query 0, even though
    # target 1 has more matches. The smaller ID wins the Phase A tie.
    targets = [np.zeros(188, np.uint8), np.zeros(200, np.uint8)]
    targets.extend(rng.integers(0, 5, n, dtype=np.uint8) for n in range(1, 46))
    matrix = rng.integers(-5, 7, (20, 20), dtype=np.int8)
    matrix[0, 0] = 5

    def pack(sequences):
        lengths = np.array(list(map(len, sequences)), dtype=np.int32)
        return np.concatenate(sequences), lengths.cumsum(dtype=np.int64)-lengths, lengths

    query = pack(queries)
    target = pack(targets)
    index = prefilter.build_kmer_index(*target, k=1, alpha_size=5)
    ids, offsets = prefilter._prefilter_c(
        *query, 1, 5, *index, 100000, len(targets), 4, 1, 6, cap,
        phase_a_topk=topk, n_threads=4, query_flat_original=query[0],
        target_flat_original=target[0], target_offsets_original=target[1],
        target_lengths_original=target[2], sub_matrix=matrix)
    for i, q in enumerate(queries):
        counts = [min(32767, np.count_nonzero(q[:, None] == t)) for t in targets]
        passing = [t for t, count in enumerate(counts) if count >= 4]
        shortlist = sorted(passing, key=lambda t: (-counts[t], t))[:topk]
        expected = sorted(shortlist, key=lambda t: (-reference(q, targets[t], matrix), t))[:cap]
        np.testing.assert_array_equal(ids[offsets[i]:offsets[i+1]], expected)


@pytest.mark.parametrize("threads, cap", [(1, 300), (4, 57)])
def test_batched_extension_matches_ordered_scores(native_filter, threads, cap):
    rng = np.random.default_rng(3847)
    matrix = rng.integers(-11, 9, (20, 20), dtype=np.int8)
    matrix[0, :3] = [1, 2, 127]
    queries = [rng.integers(0, 21, n, dtype=np.uint8) for n in (63, 64, 65, 78, 79, 80, 129)]
    queries.append(np.zeros(257, dtype=np.uint8))
    targets = [rng.integers(0, 21, n, dtype=np.uint8)
               for n in rng.permutation([*range(64, 160), *range(257, 397), 19, 39])]
    for t in targets:
        t[::31] = 255
    # Exercise tied scores and the byte retry boundary in different lanes.
    for i, length in zip((0, 15, 31, 63, 127, 191), (254, 255, 256, 255, 254, 257)):
        targets[i] = np.zeros(length, dtype=np.uint8)
    targets[62] = np.full(270, 2, dtype=np.uint8)
    targets[67] = targets[1].copy()

    def pack(sequences):
        lengths = np.array(list(map(len, sequences)), dtype=np.int32)
        offsets = lengths.cumsum(dtype=np.int64) - lengths
        # Exactly one valid posting per sequence makes all counts equal.
        remapped = np.full(lengths.sum(), 20, dtype=np.uint8)
        remapped[offsets] = 0
        return remapped, offsets, lengths

    query, target = pack(queries), pack(targets)
    index = prefilter.build_kmer_index(*target, k=1, alpha_size=20, target_only=True)
    topk = len(targets) - 1
    ids, offsets = prefilter._prefilter_c(
        *query, 1, 20, *index, 1000, len(targets), 1, 1, 6, cap,
        phase_a_topk=topk, n_threads=threads, query_flat_original=np.concatenate(queries),
        target_flat_original=np.concatenate(targets), target_offsets_original=target[1],
        target_lengths_original=target[2], sub_matrix=matrix)
    for i, q in enumerate(queries):
        expected = sorted(range(topk), key=lambda t: (-reference(q, targets[t], matrix), t))
        np.testing.assert_array_equal(ids[offsets[i]:offsets[i+1]], expected[:cap])


@pytest.mark.parametrize("count", [11, 12, 23, 24, 31, 32, 33, 63, 64, 65])
def test_short_target_padding_and_optional_workspace(native_filter, count):
    rng = np.random.default_rng(921)
    query = rng.integers(0, 20, 257, dtype=np.uint8)
    lengths = np.linspace(64, 127, count, dtype=np.int32)
    offsets = lengths.cumsum(dtype=np.int64) - lengths
    # Mix all three anchor positions, including both parities of the
    # centered diagonal and a maximal length spread in one bin.
    targets = []
    for i, n in enumerate(lengths):
        start = (len(query) - n) * (i % 3) // 2
        targets.append(query[start:start+n])
    matrix = np.full((20, 20), -4, dtype=np.int8)
    np.fill_diagonal(matrix, 2)
    seed = np.zeros(lengths.sum(), dtype=np.uint8)
    index = prefilter.build_kmer_index(seed, offsets, lengths, k=1, alpha_size=1)
    expected = sorted(range(count), key=lambda i: (-reference(query, targets[i], matrix), i))
    lib, _ = prefilter._load_c_prefilter()
    lib.fail_workspace.restype = None
    for allocation in (-1, 2):  # After the required counts and heap.
        lib.fail_workspace(allocation)
        try:
            ids, _ = prefilter._prefilter_c(
                np.zeros_like(query), np.array([0]), np.array([len(query)]), 1, 1,
                *index, 100000, count, 1, 1, 6, count, phase_a_topk=count, n_threads=1,
                query_flat_original=query, target_flat_original=np.concatenate(targets),
                target_offsets_original=offsets, target_lengths_original=lengths, sub_matrix=matrix)
        finally:
            lib.fail_workspace(-1)
        np.testing.assert_array_equal(ids, expected)


def reference(query, target, matrix):
    best = 0
    difference = len(target) - len(query)
    for offset in (0, int(difference / 2), difference):
        total = 0
        for a, b in zip(query[max(-offset, 0):], target[max(offset, 0):]):
            value = int(matrix[a, b]) if a < 20 and b < 20 else -4
            total = max(0, total + value)
            best = max(best, total)
    return best


@pytest.mark.parametrize("exception", [None, "asymmetric", "low", "high"])
def test_packed_symmetric_extension_and_fallback(extension, exception):
    # Two positive anchors expose even negative substitution values in
    # the local optimum. Exercise both orientations of every packed entry.
    matrix = np.fromfunction(lambda i, j: (i*11 + j*7) % 16 - 4, (20, 20), dtype=int)
    matrix = (np.tril(matrix) + np.tril(matrix, -1).T).astype(np.int8)
    matrix[0, 0] = 11
    if exception == "asymmetric":
        matrix[19, 18], matrix[18, 19] = 7, -4
    elif exception == "low":
        matrix[19, 19] = -5
    elif exception == "high":
        matrix[19, 19] = 12
    q = np.full(129, 20, dtype=np.uint8)
    t = np.full(129, 255, dtype=np.uint8)
    q[62:65] = t[62:65] = 0
    for i in (*range(21), 255):
        for j in (*range(21), 255):
            q[63], t[63] = i, j
            expected = 22 + (int(matrix[i, j]) if max(i, j) < 20 else -4)
            assert extension(q.ctypes.data, len(q), t.ctypes.data, len(t), matrix.ctypes.data) == expected
    q.fill(0)
    assert extension(q.ctypes.data, len(q), q.ctypes.data, len(q), matrix.ctypes.data) == 129 * 11


def test_extension_offsets_and_matrix_orientation(extension):
    rng = np.random.default_rng(2411)
    matrix = rng.integers(-128, 128, (20, 20), dtype=np.int8)
    alphabet = np.array([*range(21), 255], dtype=np.uint8)
    sequences = [rng.choice(alphabet, size=n) for n in (*range(19), 127, 128, 129, 512)]
    for query in sequences:
        for target in sequences:
            actual = extension(query.ctypes.data, len(query), target.ctypes.data,
                               len(target), matrix.ctypes.data)
            assert actual == reference(query, target, matrix)


@pytest.mark.parametrize("value, expected", [(127, 127000), (-128, 0)])
def test_extension_long_runs(extension, value, expected):
    query = np.zeros(1000, dtype=np.uint8)
    matrix = np.full((20, 20), value, dtype=np.int8)
    assert extension(query.ctypes.data, 1000, query.ctypes.data, 1000,
                     matrix.ctypes.data) == expected


def test_extension_block_boundaries(extension):
    rng = np.random.default_rng(23041)
    matrix = rng.integers(-8, 7, (20, 20), dtype=np.int8)
    alphabet = np.array([*range(21), 21, 31, 64, 128, 255], dtype=np.uint8)
    for n in range(63, 257):
        q = rng.choice(alphabet, size=n)
        t = rng.choice(alphabet, size=320-n//2)
        for a, b in ((q, t), (t, q)):
            actual = extension(a.ctypes.data, len(a), b.ctypes.data, len(b), matrix.ctypes.data)
            assert actual == reference(a, b, matrix)


@pytest.mark.parametrize("split", [16, 32, 48, 64, 80, 96, 112])
def test_extension_crosses_lane_boundary_then_resets(extension, split):
    q = np.zeros(160, dtype=np.uint8)
    t = np.ones_like(q)
    t[split-12:split+13] = 0
    t[split+14:split+30] = 0
    matrix = np.full((20, 20), -128, dtype=np.int8)
    matrix[0, 0] = 5
    assert extension(q.ctypes.data, len(q), t.ctypes.data, len(t), matrix.ctypes.data) == 125


@pytest.mark.parametrize("boundary", [-128, -4, 0, 1, 2, 11, 127])
def test_carry_into_first_byte(extension, boundary):
    # The first block ends at 126. A score >= 127 must be recomputed
    # without byte saturation, including for a one-residue final block.
    q = np.zeros(65, dtype=np.uint8)
    t = np.zeros_like(q)
    t[0], t[64] = 1, 2
    matrix = np.full((20, 20), -4, dtype=np.int8)
    matrix[0, 0] = 2
    matrix[0, 2] = matrix[2, 0] = boundary
    actual = extension(q.ctypes.data, len(q), t.ctypes.data, len(t), matrix.ctypes.data)
    assert actual == 126 + max(0, boundary)


@pytest.mark.parametrize("start", [0, 15, 16, 31, 63, 64])
@pytest.mark.parametrize("first,second,peak", [
    (-128, -128, 0), (-128, 11, 11), (8, -4, 8), (6, 11, 17),
    (125, 1, 126), (126, 1, 127), (127, 127, 254),
])
def test_extension_pair_suffix(extension, start, first, second, peak):
    q = np.zeros(66, dtype=np.uint8)
    t = np.zeros_like(q)
    t[start:start+2] = [1, 2]
    matrix = np.full((20, 20), -4, dtype=np.int8)
    matrix[0, 1] = matrix[1, 0] = first
    matrix[0, 2] = matrix[2, 0] = second
    assert extension(q.ctypes.data, len(q), t.ctypes.data, len(t), matrix.ctypes.data) == peak


@pytest.mark.parametrize("peak", [126, 127, 128, 254])
def test_extension_carry_and_reset(extension, peak):
    q = np.zeros(512, dtype=np.uint8)
    t = np.ones_like(q)
    t[59:59+peak] = 0
    t[-120:] = 0
    matrix = np.full((20, 20), -128, dtype=np.int8)
    matrix[0, 0] = 1
    assert extension(q.ctypes.data, len(q), t.ctypes.data, len(t), matrix.ctypes.data) == peak
