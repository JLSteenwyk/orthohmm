"""Compare alignment scores and both traced sequences with a full-table oracle."""
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pytest

from orthohmm.search import msa_center_star as msa


@pytest.fixture(scope="module", params=("portable", "native"))
def compiled(tmp_path_factory, request):
    if sys.platform != "linux" or not shutil.which("gcc"):
        pytest.skip("Linux GCC/OpenMP required")
    root = tmp_path_factory.mktemp("pair_align")
    (root / "csrc").mkdir()
    source = Path(msa.__file__).parent / "csrc" / "pair_align.c"
    flags = ["-march=native"] if request.param == "native" else []
    subprocess.run(["gcc", "-O3", *flags, "-fopenmp", "-fPIC", "-shared", str(source),
                    "-o", str(root / "csrc" / "pair_align.so")], check=True)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(msa, "__file__", str(root / "msa_center_star.py"))
        patch.setattr(msa, "_pa_lib", None)
        yield msa._load_pair_align()


def reference(a, b, matrix, opening, extend, band):
    scores = np.full((len(a)+1, len(b)+1), -1000000, dtype=np.int64)
    dirs = np.zeros_like(scores)
    scores[0, 0] = 0
    scores[0, 1:] = opening + extend * np.arange(len(b))
    scores[1:, 0] = opening + extend * np.arange(len(a))
    dirs[0, 1:] = 3
    dirs[1:, 0] = 2
    for i, x in enumerate(a, 1):
        for j, y in enumerate(b, 1):
            if band and abs(j - i * len(b) // len(a)) > band:
                continue
            options = [
                scores[i-1, j-1] + (matrix[x, y] if x < 20 and y < 20 else 0),
                scores[i-1, j] + (extend if dirs[i-1, j] == 2 else opening),
                scores[i, j-1] + (extend if dirs[i, j-1] == 3 else opening),
            ]
            scores[i, j] = max(options)
            dirs[i, j] = options.index(max(options)) + 1
    i, j = len(a), len(b)
    left, right = [], []
    while dirs[i, j]:
        d = dirs[i, j]
        left.append(a[i-1] if d != 3 else 20)
        right.append(b[j-1] if d != 2 else 20)
        i -= int(d != 3)
        j -= int(d != 2)
    return scores[-1, -1], left[::-1], right[::-1]


@pytest.mark.parametrize("band", [0, 1, 9])
@pytest.mark.parametrize("ties", [False, True])
def test_scores_directions_and_reused_workspace(compiled, band, ties):
    rng = np.random.default_rng(307)
    lengths_to_test = (1, 33, 16, 0, 7, 31, 2, 65, 17, 63, 64, 97)
    seqs = [rng.integers(0, 23, n, dtype=np.uint8) for n in lengths_to_test]
    seqs[1][15] = 255
    seqs[-1][16::17] = 255
    flat = np.concatenate(seqs)
    lengths = np.array(list(map(len, seqs)), dtype=np.int32)
    offsets = lengths.cumsum(dtype=np.int64) - lengths
    matrix = rng.integers(-20, 10, (20, 20), dtype=np.int8)
    opening, extend = -12, -3
    if ties:
        opening, extend = 0, 0
        matrix.fill(0)
    pairs = np.array([(i, j) for i in range(len(seqs)) for j in range(len(seqs))], dtype=np.int32)
    scores = np.zeros(len(pairs), dtype=np.int32)
    sizes = np.empty_like(scores)
    width = int(2 * lengths.max() + 1)
    left = np.full((len(pairs), width), 251, dtype=np.uint8)
    right = left.copy()
    compiled.pair_align_set_num_threads(2)
    compiled.batch_pair_align_c(flat.ctypes.data, offsets.ctypes.data, lengths.ctypes.data,
                                matrix.ctypes.data, opening, extend, pairs.ctypes.data,
                                len(pairs), band, left.ctypes.data, right.ctypes.data,
                                sizes.ctypes.data, width, scores.ctypes.data)
    for p, (i, j) in enumerate(pairs):
        score, lseq, rseq = reference(seqs[i], seqs[j], matrix, opening, extend, band)
        assert scores[p] == score and sizes[p] == len(lseq)
        assert left[p, :sizes[p]].tolist() == lseq
        assert right[p, :sizes[p]].tolist() == rseq
        assert left[p, sizes[p]] == right[p, sizes[p]] == 251


@pytest.mark.parametrize("a_len,b_len,opening,extend,match", [
    (95, 97, -12, -3, 3),
    (96, 65, 0, 0, 0),
    (97, 64, -128, -512, -127),  # boundary outside the narrow range
    (97, 99, 300, 1, -128),  # internal positive gap overflow
    (259, 260, -12, -3, 127),  # internal match overflow
    (97, 96, -32768, 0, -128),
])
def test_diagonal_score_range_and_tails(compiled, a_len, b_len, opening, extend, match):
    a = np.arange(a_len, dtype=np.uint8) % 20
    b = np.arange(b_len, dtype=np.uint8) % 20
    matrix = np.full((20, 20), match, dtype=np.int8)
    if match == 3:
        # Exercise all matrix regions and neutral unknown residues.
        matrix[:] = np.random.default_rng(406).integers(-128, 128, matrix.shape, dtype=np.int8)
        a[31::32], b[::33] = 255, 20
    flat = np.concatenate((a, b))
    lens = np.array([a_len, b_len], dtype=np.int32)
    offsets = np.array([0, a_len], dtype=np.int64)
    pairs = np.array([(0, 1), (1, 0)], dtype=np.int32)
    width = a_len + b_len + 1
    left = np.full((2, width), 252, dtype=np.uint8)
    right = left.copy()
    sizes = np.zeros(2, dtype=np.int32)
    scores = np.zeros_like(sizes)
    compiled.pair_align_set_num_threads(1)
    compiled.batch_pair_align_c(flat.ctypes.data, offsets.ctypes.data, lens.ctypes.data,
                                matrix.ctypes.data, opening, extend, pairs.ctypes.data, 2, 0,
                                left.ctypes.data, right.ctypes.data, sizes.ctypes.data, width,
                                scores.ctypes.data)
    for p, (x, y) in enumerate(((a, b), (b, a))):
        score, lseq, rseq = reference(x, y, matrix, opening, extend, 0)
        assert scores[p] == score and sizes[p] == len(lseq)
        assert left[p, :sizes[p]].tolist() == lseq
        assert right[p, :sizes[p]].tolist() == rseq
        assert left[p, sizes[p]] == right[p, sizes[p]] == 252
