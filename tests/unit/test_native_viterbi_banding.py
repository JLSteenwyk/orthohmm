"""Compile current source so installed/stale binaries cannot mask regressions."""

import ctypes
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pytest

from orthohmm.search import viterbi


@pytest.fixture(scope="module", params=("full", "boundary", "shuffle"))
def compiled_kernel(tmp_path_factory, request):
    compiler = shutil.which("gcc")
    if sys.platform != "linux" or compiler is None:
        pytest.skip("Native regression requires Linux GCC/OpenMP")
    source = Path(viterbi.__file__).parent / "csrc/hmm_viterbi.c"
    library = tmp_path_factory.mktemp("banding_kernel") / "hmm_viterbi.so"
    flags = ["-DHMM_VITERBI_BOUNDARY_CLEAR_ONLY=1"] if request.param == "boundary" else []
    if request.param == "shuffle":
        flags.append("-DHMM_DISABLE_VBMI=1")
    subprocess.run([compiler, "-O3", "-fopenmp", "-shared", "-fPIC", "-march=native", *flags,
                    str(source), "-o", str(library)], check=True, capture_output=True)
    lib = ctypes.CDLL(str(library))
    lib.hmm_have_avx2.argtypes = []
    lib.hmm_have_avx2.restype = ctypes.c_int32
    if not lib.hmm_have_avx2():
        pytest.skip("Native host has no compiled AVX2 backend")
    lib.hmm_multipair_width.restype = ctypes.c_int32
    assert lib.hmm_multipair_width() in ({16} if request.param == "shuffle" else {8, 16, 32, 64})
    lib.hmm_set_num_threads.argtypes = [ctypes.c_int32]
    lib.hmm_set_num_threads.restype = None
    for name in ("batch_hmm_viterbi_c", "batch_hmm_viterbi_multipair_avx2_c", "batch_hmm_viterbi_multipair_recurrence_c"):
        function = getattr(lib, name)
        function.argtypes = [ctypes.c_void_p] * 9 + [ctypes.c_int32, ctypes.c_int32, ctypes.c_void_p]
        function.restype = None
    lib.batch_hmm_viterbi_avx2_c.argtypes = [ctypes.c_void_p] * 9 + [ctypes.c_int32] * 3 + [ctypes.c_void_p]
    lib.batch_hmm_viterbi_avx2_c.restype = None
    lib.batch_hmm_viterbi_int16_c.argtypes = lib.batch_hmm_viterbi_avx2_c.argtypes + [ctypes.c_void_p]
    lib.batch_hmm_viterbi_int16_c.restype = None
    return lib


@pytest.fixture(scope="module")
def boundary_data():
    rng = np.random.Generator(np.random.PCG64(20260920))
    lengths = np.array([1, 31, 49, 50, 51, 64], dtype=np.int32)
    # Sorting still leaves a 51-residue target in the first eight-lane batch.
    target_lengths = np.array([0, 1, 8, 9, 31, 49, 50, 51, 52, 64, 129, 130, 200], dtype=np.int32)
    emissions = rng.integers(-5, 11, (int(lengths.sum()), 20), dtype=np.int8)
    insert = np.full(20, -1, dtype=np.int8)
    transitions = np.array([0, -12, -12, -2, -3, -2, -3], dtype=np.int32)
    offsets = np.concatenate(([0], np.cumsum(lengths, dtype=np.int64)[:-1]))
    target_offsets = np.concatenate(([0], np.cumsum(target_lengths, dtype=np.int64)[:-1]))
    targets = rng.integers(0, 21, int(target_lengths.sum()), dtype=np.uint8)
    pairs = np.array([(q, t) for q in range(len(lengths)) for t in range(len(target_lengths))], dtype=np.int32)
    return emissions, insert, transitions, offsets, lengths, targets, target_offsets, target_lengths, pairs


@pytest.mark.parametrize("length", [61, 63, 64, 65, 79, 80, 81])
def test_workspace_tail_lengths(compiled_kernel, length, monkeypatch):
    """End the final target exactly at the array boundary, with several work chunks."""
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    offsets = np.zeros(1, dtype=np.int64)
    lengths = np.array([length], dtype=np.int32)
    data = (np.full((length, 20), 4, dtype=np.int8), np.full(20, -1, dtype=np.int8),
            np.array([0, -12, -12, -1, -1, -1, -1], dtype=np.int32),
            offsets, lengths, np.zeros(length, dtype=np.uint8), offsets, lengths,
            np.zeros((129, 2), dtype=np.int32))
    expected = np.full(129, 4 * length, dtype=np.int32)
    for use_avx2 in (False, True):
        scores = viterbi.batch_viterbi_c(*data, 16, n_threads=4, use_avx2=use_avx2)
        np.testing.assert_array_equal(scores, expected)
    scores, retries = viterbi.batch_viterbi_int16_c(*data, 16, n_threads=4)
    assert not retries
    np.testing.assert_array_equal(scores, expected)
    np.testing.assert_array_equal(viterbi.batch_viterbi_multipair_c(*data, 16, n_threads=4), expected)


def test_maximum_band_is_unrestricted(compiled_kernel, boundary_data, monkeypatch):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    width = np.iinfo(np.int32).max
    expected = viterbi.batch_viterbi_c(*boundary_data, 0, n_threads=1)
    assert expected.max() > 0
    for avx2 in (False, True):
        scores = viterbi.batch_viterbi_c(*boundary_data, width, n_threads=1, use_avx2=avx2)
        np.testing.assert_array_equal(scores, expected)
    scores, _ = viterbi.batch_viterbi_int16_c(*boundary_data, width, n_threads=1)
    np.testing.assert_array_equal(scores, expected)
    for mode in ("division", "recurrence"):
        scores = viterbi.batch_viterbi_multipair_c(
            *boundary_data, width, n_threads=1, band_center_mode=mode)
        np.testing.assert_array_equal(scores, expected)


@pytest.mark.parametrize("band", [0, 1, 8, 64, 128])
@pytest.mark.parametrize("order", ["original", "reverse", "shuffle"])
@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("mode", ["division", "recurrence"])
def test_per_pair_band_semantics(compiled_kernel, boundary_data, monkeypatch, band, order, threads, mode):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    pairs = boundary_data[-1]
    reference = viterbi.batch_viterbi_score(*boundary_data, band)
    scalar = viterbi.batch_viterbi_c(*boundary_data, band, n_threads=1)
    np.testing.assert_array_equal(scalar, reference)
    indices = np.arange(len(pairs))
    if order == "reverse":
        indices = indices[::-1].copy()
    elif order == "shuffle":
        np.random.Generator(np.random.PCG64(20260921)).shuffle(indices)
    actual = viterbi.batch_viterbi_multipair_c(*boundary_data[:-1], pairs[indices], band,
                                             n_threads=threads, band_center_mode=mode)
    np.testing.assert_array_equal(actual, reference[indices])


@pytest.mark.parametrize("mode", [None, True, "approximate", [], np.array(["recurrence"])])
def test_invalid_center_mode_is_rejected_before_loading_native_code(monkeypatch, mode):
    monkeypatch.setattr(viterbi, "_load_c_hmm", lambda: pytest.fail("Invalid mode must fail before loading"))
    with pytest.raises(ValueError, match="Band-center mode"):
        viterbi.batch_viterbi_multipair_c(*([None] * 9), 64, band_center_mode=mode)


def test_missing_recurrence_export_does_not_silently_fall_back(monkeypatch):
    from types import SimpleNamespace
    monkeypatch.setattr(viterbi, "_load_c_hmm", lambda: (SimpleNamespace(batch_hmm_viterbi_multipair_avx2_c=object()), True))
    with pytest.raises(RuntimeError, match="recurrence mode not available"):
        viterbi.batch_viterbi_multipair_c(*([None] * 9), 64, band_center_mode="recurrence")


def test_eight_lane_table_boundaries(compiled_kernel, monkeypatch):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    # Force eight-lane groups even on wide hosts. Columns cross the 16-byte
    # lookup boundary, include masked indices and finish with a scalar tail.
    letters = np.array([0, 15, 16, 17, 18, 19, 20, 255, 128], dtype=np.uint8)
    targets = np.full((9, 3), [1, 0, 2], dtype=np.uint8)
    targets[:, 1] = letters
    match = np.full((2, 20), -30, dtype=np.int8)
    match[0, 1] = match[1, 2] = 40
    insert = np.arange(-15, 5, dtype=np.int8)
    data = (match, insert, np.zeros(7, dtype=np.int32), np.array([0], dtype=np.int64),
            np.array([2], dtype=np.int32), targets.ravel(), np.arange(9, dtype=np.int64) * 3,
            np.full(9, 3, dtype=np.int32), np.array([(0, i) for i in range(9)], dtype=np.int32))
    expected = viterbi.batch_viterbi_c(*data, 0, n_threads=1)
    np.testing.assert_array_equal(expected, [65, 80, 81, 82, 83, 84, 79, 79, 79])
    actual = viterbi.batch_viterbi_multipair_c(*data, 0, n_threads=1)
    np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("score", [32766, 32767, 32768])
def test_word_overflow_after_complete_group(compiled_kernel, monkeypatch, score):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    # Saturation in the second AVX2 group must retry from that group,
    # preserving the first group and the following partial group.
    length = 259
    emissions = np.full((length, 20), -128, dtype=np.int8)
    emissions[:, 0] = 127
    emissions[-1, 0] = score - 127 * (length-1)
    emissions[:, 19] = 1
    targets = np.full((41, length), 19, dtype=np.uint8)
    targets[31] = 0
    targets[5] = 255
    targets[32] = 64
    targets[40] = 20
    data = (emissions, np.full(20, -1, dtype=np.int8),
            np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32),
            np.zeros(1, dtype=np.int64), np.array([length], dtype=np.int32),
            targets.ravel(), np.arange(41, dtype=np.int64)*length,
            np.full(41, length, dtype=np.int32), np.array([(0, i) for i in range(41)], dtype=np.int32))
    expected = np.full(41, length, dtype=np.int32)
    expected[31] = score
    expected[[5, 32, 40]] = 0
    actual = viterbi.batch_viterbi_multipair_c(*data, 64, n_threads=1)
    np.testing.assert_array_equal(actual, expected)


def test_signed_tables_and_wide_scores(compiled_kernel, monkeypatch):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    length = 300
    rng = np.random.default_rng(43)
    emissions = rng.integers(-128, 128, (length, 20), dtype=np.int8)
    emissions[:, 0] = 127
    insert = rng.integers(-128, 0, 20, dtype=np.int8)
    targets = rng.integers(0, 21, (16, length), dtype=np.uint8)
    targets[0] = 0
    targets[1] = 20
    data = (emissions, insert, np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32),
            np.zeros(1, dtype=np.int64), np.array([length], dtype=np.int32), targets.ravel(),
            np.arange(16, dtype=np.int64) * length, np.full(16, length, dtype=np.int32),
            np.array([(0, t) for t in range(16)], dtype=np.int32))
    expected = viterbi.batch_viterbi_c(*data, 64, n_threads=1)
    assert expected[0] == 127 * length and expected[1] == 0
    actual = viterbi.batch_viterbi_multipair_c(*data, 64, n_threads=4)
    np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("band", [0, 1, 7, 64])
@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("uniform", [True, False])
def test_mixed_vector_widths_and_repeated_left_boundary(compiled_kernel, monkeypatch, band, threads, uniform):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    rng = np.random.default_rng(20261222)
    lengths = np.array([0, 2, 49, 50, 51, 113, 281, 518, 701], dtype=np.int32)
    # Shorter targets cause consecutive profile rows to share a left edge
    # after it advances. Include zero-length lanes and a partial last group.
    targets = np.array([0, 1, 3, 17, 19, 21, 28, 31, 32, 33, 41, 42, 48, 49, 50, 51,
                        *range(61, 200, 6), 279, 552, 861], dtype=np.int32)
    pairs = np.array([(q, t) for q in range(len(lengths)) for t in range(len(targets))],
                     dtype=np.int32)
    rng.shuffle(pairs)
    data = (rng.integers(-5, 12, (int(lengths.sum()), 20), dtype=np.int8),
            np.full(20, -1, dtype=np.int8) if uniform else rng.integers(-5, 2, 20, dtype=np.int8),
            np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32),
            lengths.cumsum(dtype=np.int64) - lengths, lengths,
            rng.integers(0, 23, int(targets.sum()), dtype=np.uint8),
            targets.cumsum(dtype=np.int64) - targets, targets, pairs)
    expected = viterbi.batch_viterbi_c(*data, band, n_threads=1)
    actual = viterbi.batch_viterbi_multipair_c(*data, band, n_threads=threads)
    np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("band", [1, 4, 13])
def test_long_lived_gaps_at_moving_lane_boundaries(compiled_kernel, monkeypatch, band):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    # Cheap gaps can carry a positive score far beyond the last valid
    # cell. Adjacent lanes enter and leave the common scan at different times.
    rng = np.random.default_rng(4182)
    lengths = np.repeat(np.arange(89, 105, dtype=np.int32), 2)
    for length in (69, 139):
        emissions = rng.integers(-45, 18, (length, 20), dtype=np.int8)
        data = (emissions, np.full(20, -1, dtype=np.int8),
                np.zeros(7, dtype=np.int32), np.zeros(1, dtype=np.int64),
                np.array([length], dtype=np.int32),
                rng.integers(0, 21, int(lengths.sum()), dtype=np.uint8),
                lengths.cumsum(dtype=np.int64) - lengths, lengths,
                np.array([(0, i) for i in range(len(lengths))], dtype=np.int32))
        expected = viterbi.batch_viterbi_c(*data, band, n_threads=1)
        actual = viterbi.batch_viterbi_multipair_c(*data, band, n_threads=1)
        np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("shortest", [0, 32])
def test_target_tiles_keep_position_and_lane_order(compiled_kernel, monkeypatch, shortest):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    rng = np.random.default_rng(2761)
    # No band: keep these 32 targets in a single batch. Cover complete,
    # masked and tail columns, including unknown letters in both halves.
    lengths = np.arange(shortest, shortest + 32, dtype=np.int32)
    offsets = lengths.cumsum(dtype=np.int64) - lengths
    residues = rng.integers(0, 21, lengths.sum(), dtype=np.uint8)
    residues[::13] = 255
    data = (rng.integers(-8, 12, (81, 20), dtype=np.int8),
            np.full(20, -1, dtype=np.int8),
            np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32),
            np.array([0], dtype=np.int64), np.array([81], dtype=np.int32),
            residues, offsets, lengths, np.array([(0, i) for i in range(32)], dtype=np.int32))
    expected = viterbi.batch_viterbi_c(*data, 0, n_threads=1)
    actual = viterbi.batch_viterbi_multipair_c(*data, 0, n_threads=1)
    np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("band", [0, 1, 64, 127, 128, 255])
def test_packed_interval_enters_and_leaves_exactly_once(compiled_kernel, monkeypatch, band):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    # In the unbanded batch the longest right endpoint + 1 is 32768.
    # Empty lanes have a zero span; shorter lanes start left of their
    # first valid cell and must not restart after their last cell.
    lengths = np.array([0, 1, 2, 3, 7, 10, 11, 13, 23, 31, 32, 33, 47, 48, 49, 50,
                        51, 52, 53, 54, 63, 64, 65, 66, 95, 96, 97, 126, 127, 128, 129,
                        267 if band else 32767], dtype=np.int32)
    rng = np.random.default_rng(1709)
    residues = rng.integers(0, 20, lengths.sum(), dtype=np.uint8)
    # Positive emissions make any extra cell at an edge observable.
    data = (rng.integers(1, 12, (57, 20), dtype=np.int8), np.full(20, -1, dtype=np.int8),
            np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32),
            np.zeros(1, dtype=np.int64), np.array([57], dtype=np.int32),
            residues, lengths.cumsum(dtype=np.int64) - lengths, lengths,
            np.array([(0, i) for i in range(len(lengths))], dtype=np.int32))
    expected = viterbi.batch_viterbi_c(*data, band, n_threads=1)
    assert expected[0] == 0
    actual = viterbi.batch_viterbi_multipair_c(*data, band, n_threads=1)
    np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("band", [0, 1, 19, 64, 111])
def test_centered_targets_ignore_padding_and_preserve_band_edges(compiled_kernel, monkeypatch, band):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    # Odd and even length spreads move the first and last residues across
    # complete tiles, partial tiles and the scalar tail of the packed data.
    rng = np.random.default_rng(6722)
    lengths = np.array([0, 1, 2, 3, 15, 16, 17, 31, 32, 33, 46, 47, 48, 49, 50, 51,
                        63, 64, 65, 79, 80, 81, 94, 95, 96, 97, 109, 110, 111, 112, 113, 114],
                       dtype=np.int32)
    residues = np.ones(lengths.sum(), dtype=np.uint8)
    emissions = np.full((127, 20), -8, dtype=np.int8)
    emissions[:, 0] = 120  # Even one unmasked zero in the padding changes the score.
    data = (emissions, np.full(20, -1, dtype=np.int8),
            np.array([0, -5, -9, -3, -2, -3, -1], dtype=np.int32),
            np.zeros(1, dtype=np.int64), np.array([len(emissions)], dtype=np.int32),
            residues, lengths.cumsum(dtype=np.int64) - lengths, lengths,
            np.array([(0, i) for i in range(32)], dtype=np.int32))
    masked = viterbi.batch_viterbi_multipair_c(*data, band, n_threads=1)
    assert not masked.any()
    residues[:] = rng.integers(0, 22, len(residues), dtype=np.uint8)
    emissions[:] = rng.integers(-16, 24, emissions.shape, dtype=np.int8)
    expected = viterbi.batch_viterbi_c(*data, band, n_threads=1)
    actual = viterbi.batch_viterbi_multipair_c(*data, band, n_threads=1)
    np.testing.assert_array_equal(actual, expected)


def test_shifted_lane_saturation_retries_without_counting_padding(compiled_kernel, monkeypatch):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    lengths = np.arange(245, 277, dtype=np.int32)
    # A single lane crosses INT16_MAX. Its neighbors must keep their
    # scores when the batch retries with wider arithmetic.
    offsets = lengths.cumsum(dtype=np.int64) - lengths
    residues = np.ones(lengths.sum(), dtype=np.uint8)
    residues[offsets[14]:offsets[15]] = 0
    emissions = np.full((300, 20), 3, dtype=np.int8)
    emissions[:, 0] = 127
    data = (emissions, np.full(20, -1, dtype=np.int8),
            np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32),
            np.zeros(1, dtype=np.int64), np.array([len(emissions)], dtype=np.int32),
            residues, offsets, lengths, np.array([(0, i) for i in range(32)], dtype=np.int32))
    expected = lengths * 3
    expected[14] = 259 * 127
    actual = viterbi.batch_viterbi_multipair_c(*data, 0, n_threads=1)
    np.testing.assert_array_equal(actual, expected)


def test_partial_groups_preserve_output_bounds_and_overflow(compiled_kernel):
    rng = np.random.default_rng(20261223)
    length = 300
    emissions = rng.integers(-8, 8, (length, 20), dtype=np.int8)
    emissions[:, 0] = 127
    targets = np.repeat([45, 300, 810, 1200], [3, 29, 4, 221]).astype(np.int32)
    offsets = targets.cumsum(dtype=np.int64) - targets
    residues = rng.integers(0, 21, int(targets.sum()), dtype=np.uint8)
    data = (emissions, np.full(20, -1, dtype=np.int8),
            np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32),
            np.zeros(1, dtype=np.int64), np.array([length], dtype=np.int32),
            residues, offsets, targets,
            np.array([(0, i) for i in range(len(targets))], dtype=np.int32))
    compiled_kernel.hmm_set_num_threads(1)
    args = [x.ctypes.data for x in data]
    expected = np.empty(len(targets), dtype=np.int32)
    for overflow in (False, True):
        if overflow:
            residues[offsets[29]:offsets[30]] = 0
        compiled_kernel.batch_hmm_viterbi_c(*args, len(targets), 7, expected.ctypes.data)
        if overflow:
            assert expected[29] == 127 * length
        for count in (1, 2, 3, 7, 13, 31, 32, 34, 36, 100, 256, 257):
            guarded = np.full(count + 64, -1234, dtype=np.int32)
            compiled_kernel.batch_hmm_viterbi_multipair_avx2_c(
                *args, count, 7, guarded[32:].ctypes.data)
            np.testing.assert_array_equal(guarded[32:-32], expected[:count])
            assert np.all(guarded[:32] == -1234) and np.all(guarded[-32:] == -1234)


@pytest.mark.parametrize("length", [79, 80, 159, 319, 320, 641])
@pytest.mark.parametrize("band", [3, 64, 128])
def test_moving_bands_preserve_paths(compiled_kernel, monkeypatch, length, band):
    """Keep matches and gaps live across row blocks, including odd midpoints."""
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    rng = np.random.default_rng(403)
    lengths = np.linspace(length // 2, length + 97, 61, dtype=np.int32)
    offsets = lengths.cumsum(dtype=np.int64) - lengths
    targets = rng.integers(0, 23, int(lengths.sum()), dtype=np.uint8)
    emissions = rng.integers(-6, 4, (length, 20), dtype=np.int8)
    emissions[:, 0] = 1
    emissions[:, 1] = 6
    # Include long runs, unknown letters near the midpoint and high scores.
    for lane in (6, 29, 40):
        targets[offsets[lane]:offsets[lane+1]] = 0
    targets[offsets[29]+length//2:offsets[29]+length//2+3] = 255
    targets[offsets[40]:offsets[41]] = 1
    tr = np.array([0, -3, -3, 0, -1, 0, -1], dtype=np.int32)
    data = (emissions, np.full(20, -1, dtype=np.int8), tr,
            np.zeros(1, dtype=np.int64), np.array([length], dtype=np.int32),
            targets, offsets, lengths, np.array([(0, i) for i in range(len(lengths))], dtype=np.int32))
    expected = viterbi.batch_viterbi_c(*data, band, n_threads=1)
    for threads in (1, 4):
        actual = viterbi.batch_viterbi_multipair_c(*data, band, n_threads=threads)
        np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("band", [1, 64, 127, 128, 255, 511])
def test_byte_scores_retry_individual_lanes(compiled_kernel, monkeypatch, band):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    # Include simultaneous byte and word saturation. Positive runs cross
    # a 255-column tile boundary and have a negative prefix and suffix.
    length = 600
    emissions = np.full((length, 20), -128, dtype=np.int8)
    emissions[:, 0] = 1
    emissions[:, 2] = 127
    targets = np.ones((64, length), dtype=np.uint8)
    expected = np.arange(64, dtype=np.int32)
    expected[[0, 15, 16, 31, 32, 47, 48, 63]] = [0, 126, 127, 254, 255, 256, 257, 510]
    for row, run in zip(targets, expected):
        row[60:60+run] = 0
    targets[9] = 2
    expected[9] = 127 * length
    data = (emissions, np.full(20, -1, dtype=np.int8),
            np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32),
            np.zeros(1, dtype=np.int64), np.array([length], dtype=np.int32),
            targets.ravel(), np.arange(64, dtype=np.int64)*length,
            np.full(64, length, dtype=np.int32), np.array([(0, i) for i in range(64)], dtype=np.int32))
    actual = viterbi.batch_viterbi_multipair_c(*data, band, n_threads=1)
    np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("saturated", [11, 12, 64])
def test_dense_byte_retries_after_first_batch(compiled_kernel, monkeypatch, saturated):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    # Three equal-length batches per query. The second may force a new
    # plan, which must preserve the first batch and the next query.
    length, count = 270, 192
    targets = np.ones((count, length), dtype=np.uint8)
    targets[64:64+saturated] = 0
    targets[-1, :254] = 0
    emissions = np.full((2*length, 20), -1, dtype=np.int8)
    emissions[:length, 0] = 1
    emissions[length:, 0] = 127
    data = (emissions, np.full(20, -1, dtype=np.int8),
            np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32),
            np.array([0, length], dtype=np.int64), np.full(2, length, dtype=np.int32),
            targets.ravel(), np.arange(count, dtype=np.int64)*length,
            np.full(count, length, dtype=np.int32),
            np.array([(q, i) for q in range(2) for i in range(count)], dtype=np.int32))
    expected = (targets == 0).sum(axis=1)
    actual = viterbi.batch_viterbi_multipair_c(*data, 64, n_threads=2)
    np.testing.assert_array_equal(actual, np.concatenate([expected, expected*127]))


def test_long_profile_runs_keep_order_and_retry_independently(compiled_kernel, monkeypatch):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    rng = np.random.default_rng(6045)
    lengths = np.sort(rng.integers(70, 204, size=545, dtype=np.int32))
    offsets = lengths.cumsum(dtype=np.int64) - lengths
    targets = rng.integers(1, 22, size=int(lengths.sum()), dtype=np.uint8)
    # Force a dense retry in one block and isolated retries at its boundaries.
    for i in (255, *range(256, 288), 511, 512, 544):
        targets[offsets[i]:offsets[i]+lengths[i]] = 0
    emissions = rng.integers(-8, 4, (256, 20), dtype=np.int8)
    emissions[:, 0] = 7
    pairs = np.array([(q, i) for q, n in enumerate((545, 257)) for i in range(n)], dtype=np.int32)
    rng.shuffle(pairs)
    data = (emissions, np.full(20, -1, dtype=np.int8),
            np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32),
            np.array([0, 128], dtype=np.int64), np.full(2, 128, dtype=np.int32),
            targets, offsets, lengths, pairs)
    expected = viterbi.batch_viterbi_c(*data, 64, n_threads=1)
    assert (expected > 255).sum() >= 36
    for threads in (1, 4):
        actual = viterbi.batch_viterbi_multipair_c(*data, 64, n_threads=threads)
        np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("penalty", [-127, -128, -129, -32767])
def test_byte_transition_bounds_and_partial_tiles(compiled_kernel, monkeypatch, penalty):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    rng = np.random.default_rng(2231)
    lengths = np.array([0, 1, 2, 50, 126, 127, 128, 129, 254, 255, 256, 257,
                        *range(480, 522), 764, 765, 766], dtype=np.int32)
    data = (rng.integers(-9, 5, (119, 20), dtype=np.int8), np.full(20, -1, dtype=np.int8),
            np.array([0, -1, -1, 0, -2, 0, penalty], dtype=np.int32),
            np.zeros(1, dtype=np.int64), np.array([119], dtype=np.int32),
            rng.integers(0, 22, lengths.sum(), dtype=np.uint8),
            lengths.cumsum(dtype=np.int64) - lengths, lengths,
            np.array([(0, i) for i in range(len(lengths))], dtype=np.int32))
    for width in (255, np.iinfo(np.int32).max):
        expected = viterbi.batch_viterbi_c(*data, width, n_threads=1)
        actual = viterbi.batch_viterbi_multipair_c(*data, width, n_threads=4)
        np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("band", [7, 64])
def test_isolated_targets_between_packed_batches(compiled_kernel, monkeypatch, band):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    rng = np.random.default_rng(329)
    length = 300
    lengths = np.repeat([0, 100, 300, 550, 900], [1, 32, 1, 32, 1]).astype(np.int32)
    offsets = lengths.cumsum(dtype=np.int64) - lengths
    residues = rng.integers(0, 22, int(lengths.sum()), dtype=np.uint8)
    residues[offsets[33]:offsets[34]] = 0
    emissions = rng.integers(-7, 9, (length, 20), dtype=np.int8)
    emissions[:, 0] = 127
    data = (emissions, np.full(20, -1, dtype=np.int8),
            np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32),
            np.zeros(1, dtype=np.int64), np.array([length], dtype=np.int32),
            residues, offsets, lengths,
            np.array([(0, i) for i in range(len(lengths))], dtype=np.int32))
    expected = viterbi.batch_viterbi_c(*data, band, n_threads=1)
    assert expected[33] == 127 * length
    actual = viterbi.batch_viterbi_multipair_c(*data, band, n_threads=1)
    np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("length,target_length,penalty", [
    (257, 257, -12), (258, 258, -12), (300, 300, -12),  # crosses signed int16 maximum
    (71, 32767, -12), (71, 32768, -12), (32767, 78, -12), (32768, 78, -12),
    (100, 100, 5), (100, 100, -40000), (100, 100, -32767),
])
def test_narrow_saturation_and_excluded_models(compiled_kernel, monkeypatch, length, target_length, penalty):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    rng = np.random.default_rng(236)
    emissions = rng.integers(-128, 128, (length, 20), dtype=np.int8)
    emissions[:, 0] = 127
    targets = rng.integers(0, 23, (65, target_length), dtype=np.uint8)
    targets[31] = 0
    targets[32] = 20
    data = (emissions, np.full(20, -1, dtype=np.int8),
            np.array([0, penalty, penalty, -1, -3, -1, -3], dtype=np.int32),
            np.zeros(1, dtype=np.int64), np.array([length], dtype=np.int32),
            targets.ravel(), np.arange(65, dtype=np.int64)*target_length,
            np.full(65, target_length, dtype=np.int32),
            np.array([(0, i) for i in range(65)], dtype=np.int32))
    expected = viterbi.batch_viterbi_c(*data, 2, n_threads=1)
    if length == target_length and penalty < 0:
        assert expected[31] == 127 * length
        assert expected[32] == 0
    actual = viterbi.batch_viterbi_multipair_c(*data, 2, n_threads=4)
    np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("extension", [0, -2, -32767])
def test_local_restart_after_negative_prefix(compiled_kernel, monkeypatch, extension):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    # A gap cannot revive a negative prefix. Count only the matching suffix,
    # even when the insertion extension costs 32768 including its emission.
    length = 96
    emit = np.full((length, 20), -128, dtype=np.int8)
    emit[48:, 0] = 11
    targets = np.ones((32, length), dtype=np.uint8)
    for lane, target in enumerate(targets):
        target[48 + lane:] = 0
    data = (emit, np.full(20, -1, dtype=np.int8),
            np.array([0, -12, -12, -2, extension, -2, -3], dtype=np.int32),
            np.zeros(1, dtype=np.int64), np.array([length], dtype=np.int32),
            targets.ravel(), np.arange(32, dtype=np.int64)*length,
            np.full(32, length, dtype=np.int32),
            np.array([(0, t) for t in range(32)], dtype=np.int32))
    expected = viterbi.batch_viterbi_c(*data, 16, n_threads=1)
    np.testing.assert_array_equal(expected, 11 * (48 - np.arange(32)))
    actual = viterbi.batch_viterbi_multipair_c(*data, 16, n_threads=1)
    np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("mi,md,im,dm", [
    (-2, -5, -9, -3), (0, 0, 0, 0), (-32767, -4, -32767, -7),
    (-6, -32767, -3, -32767), (-16384, -16384, -16384, -16385),
])
def test_gap_open_and_return_costs(compiled_kernel, monkeypatch, mi, md, im, dm):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    # Two conserved regions separated by an insertion or deletion. Very
    # negative combined costs must not wrap into favorable transitions.
    rng = np.random.default_rng(418)
    query = rng.integers(0, 20, 96, dtype=np.uint8)
    emit = np.full((len(query), 20), -20, dtype=np.int8)
    emit[np.arange(len(query)), query] = 11
    variants = (np.insert(query, 48, [20] * 7), np.delete(query, np.s_[48:55]))
    targets = [variants[i % 2] for i in range(64)]
    lengths = np.array([len(t) for t in targets], dtype=np.int32)
    data = (emit, np.full(20, -1, dtype=np.int8),
            np.array([0, mi, md, im, -2, dm, -3], dtype=np.int32),
            np.zeros(1, dtype=np.int64), np.array([len(query)], dtype=np.int32),
            np.concatenate(targets), lengths.cumsum(dtype=np.int64) - lengths,
            lengths, np.array([(0, t) for t in range(len(targets))], dtype=np.int32))
    expected = viterbi.batch_viterbi_c(*data, 16, n_threads=1)
    actual = viterbi.batch_viterbi_multipair_c(*data, 16, n_threads=1)
    np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("band", [0, 1, 8, 16, 31, 64])
@pytest.mark.parametrize("gap", [1, 15, 16, 17, 31, 32, 33, 49, 65])
@pytest.mark.parametrize("length", [161, 321])
def test_column_scan_across_insertion_and_band_edges(compiled_kernel, monkeypatch, band, gap, length):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    # Exercise the narrow result and the full-precision retry separately.
    split = length // 2 - 1
    emissions = np.full((length, 20), -128, dtype=np.int8)
    emissions[:split, 0] = 127
    emissions[split:, 1] = 127
    target = np.array([0]*split + [2]*gap + [1]*(length-split), dtype=np.uint8)
    data = (emissions, np.full(20, -1, dtype=np.int8),
            np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32),
            np.zeros(1, dtype=np.int64), np.array([length], dtype=np.int32),
            target, np.zeros(1, dtype=np.int64), np.array([len(target)], dtype=np.int32),
            np.array([[0, 0]], dtype=np.int32))
    for inserted in (2, 20, 255):
        target[split:split+gap] = inserted
        expected = viterbi.batch_viterbi_c(*data, band, n_threads=1)
        if band in (0, 64) and inserted == 2:
            assert expected[0] == length*127 - 14 - 4*(gap-1)
        actual = viterbi.batch_viterbi_multipair_c(*data, band, n_threads=1)
        np.testing.assert_array_equal(actual, expected)


def test_isolated_score_at_saturation(compiled_kernel, monkeypatch):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    length = 259
    emissions = np.full((length, 20), 127, dtype=np.int8)
    sizes = np.array([length], dtype=np.int32)
    offsets = np.zeros(1, dtype=np.int64)
    pairs = np.array([[0, 0]], dtype=np.int32)
    transitions = np.array([0, -32767, -32767, -1, -32767, -1, -32767], dtype=np.int32)
    for extra in (0, 1, 2):
        emissions[-1] = extra
        scores = viterbi.batch_viterbi_multipair_c(
            emissions, np.full(20, -1, dtype=np.int8), transitions, offsets, sizes,
            np.zeros(length, dtype=np.uint8), offsets, sizes, pairs, 64, n_threads=1)
        assert scores.tolist() == [32766 + extra]


@pytest.mark.parametrize("band", [0, 1, 64])
@pytest.mark.parametrize("threads", [1, 4])
def test_zero_length_profiles_long_targets_and_scalar_tails_match(compiled_kernel, monkeypatch, band, threads):
    monkeypatch.setattr(viterbi, "_c_hmm_lib", compiled_kernel)
    monkeypatch.setattr(viterbi, "_c_hmm_available", True)
    rng = np.random.Generator(np.random.PCG64(20261013))
    lengths = np.array([0, 1, 2, 7, 49, 50, 51, 97], dtype=np.int32)
    target_lengths = np.array([0, 1, 3, 49, 50, 51, 89, 100, 201, 512], dtype=np.int32)
    offsets = np.concatenate(([0], np.cumsum(lengths, dtype=np.int64)[:-1]))
    target_offsets = np.concatenate(([0], np.cumsum(target_lengths, dtype=np.int64)[:-1]))
    emissions = rng.integers(-5, 11, (int(lengths.sum()), 20), dtype=np.int8)
    targets = rng.integers(0, 21, int(target_lengths.sum()), dtype=np.uint8)
    pairs = np.array([(q, t) for q in range(len(lengths)) for t in range(len(target_lengths))], dtype=np.int32)
    data = (emissions, np.full(20, -1, dtype=np.int8), np.array([0, -12, -12, -2, -3, -2, -3], dtype=np.int32),
            offsets, lengths, targets, target_offsets, target_lengths, pairs)
    before = [a.tobytes() for a in data]
    scalar = viterbi.batch_viterbi_c(*data, band, n_threads=1)
    division = viterbi.batch_viterbi_multipair_c(*data, band, n_threads=threads)
    recurrence = viterbi.batch_viterbi_multipair_c(*data, band, n_threads=threads, band_center_mode="recurrence")
    np.testing.assert_array_equal(division, scalar)
    np.testing.assert_array_equal(recurrence, scalar)
    assert [a.tobytes() for a in data] == before
    empty = viterbi.batch_viterbi_multipair_c(*data[:-1], np.empty((0, 2), dtype=np.int32), band,
                                            n_threads=threads, band_center_mode="recurrence")
    assert empty.shape == (0,) and empty.dtype == np.int32
