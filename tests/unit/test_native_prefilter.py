"""Verify individual extension scores even when a ranking would be unchanged."""
import ctypes
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pytest

from orthohmm.search import prefilter


@pytest.fixture(scope="module")
def compiled(tmp_path_factory):
    compiler = shutil.which("gcc")
    if sys.platform != "linux" or compiler is None:
        pytest.skip("Native regression requires Linux GCC/OpenMP")
    directory = Path(prefilter.__file__).parent / "csrc"
    output = tmp_path_factory.mktemp("extension") / "csrc" / "kmer_prefilter.so"
    output.parent.mkdir()
    wrapper = """
    #include "kmer_prefilter.c"
    int32_t score(uint8_t *q, int32_t nq, uint8_t *t, int32_t nt, int8_t *m) {
        int8_t scores[256 * 256];
        prepare_scores(scores, m);
        return ungapped_extend_3diag(q, nq, t, nt, scores);
    }
    """
    subprocess.run([compiler, "-O3", "-shared", "-fPIC", "-fopenmp", "-I", str(directory),
                    "-x", "c", "-", "-o", str(output)], input=wrapper, text=True, check=True)
    return output


@pytest.fixture(scope="module")
def extension(compiled):
    score = ctypes.CDLL(str(compiled)).score
    score.argtypes = [ctypes.c_void_p, ctypes.c_int32, ctypes.c_void_p,
                      ctypes.c_int32, ctypes.c_void_p]
    score.restype = ctypes.c_int32
    return score


@pytest.mark.parametrize("threads", [1, 4])
def test_tied_shortlist_and_extension_order(monkeypatch, compiled, threads):
    monkeypatch.setattr(prefilter, "__file__", str(compiled.parents[1] / "prefilter.py"))
    monkeypatch.setattr(prefilter, "_c_pf_lib", None)
    monkeypatch.setattr(prefilter, "_c_pf_available", None)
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
