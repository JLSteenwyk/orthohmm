"""Paired native CPU diagnostics. Never substitute these for CLI timings."""
import argparse
import ctypes
import json
from pathlib import Path
import statistics
import subprocess
import time

import numpy as np

from profile_cli import digest, pin_cores


def compile_kernel(source, output, flags, *, arch="native"):
    argv = ["gcc", "-O3", "-march="+arch, "-mavx2", "-fopenmp", "-shared", "-fPIC",
            *flags, str(source), "-o", str(output)]
    subprocess.run(argv, check=True)
    lib = ctypes.CDLL(str(output))
    lib.hmm_set_num_threads.argtypes = [ctypes.c_int32]
    lib.hmm_set_num_threads.restype = None
    lib.hmm_set_num_threads(1)
    for key in ("batch_hmm_viterbi_c", "batch_hmm_viterbi_multipair_avx2_c"):
        f = getattr(lib, key)
        f.argtypes = [ctypes.c_void_p]*9 + [ctypes.c_int32]*2 + [ctypes.c_void_p]
        f.restype = None
    metadata = dict(argv=argv, source=digest(source), binary=digest(output))
    if hasattr(lib, "hmm_multipair_width"):
        metadata["width"] = lib.hmm_multipair_width()
    if arch == "x86-64-v3" and metadata.get("width") not in (8, 16):
        raise RuntimeError("AVX2 trial requires an eight- or sixteen-lane kernel")
    return lib, metadata


def batch(nq, lo, hi, nt, seed, varying_insert=False):
    rng = np.random.default_rng(seed)
    lengths = rng.integers(lo, hi, nq, dtype=np.int32)
    targets = np.sort(rng.integers(lo, hi, nt, dtype=np.int32))
    def offsets(x):
        return x.cumsum(dtype=np.int64)-x
    emissions = rng.integers(-4, 12, (int(lengths.sum()), 20), dtype=np.int8)
    insert = (rng.integers(-5, 2, 20, dtype=np.int8) if varying_insert
              else np.full(20, -1, dtype=np.int8))
    transitions = np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32)
    residues = rng.integers(0, 21, int(targets.sum()), dtype=np.uint8)
    pairs = np.array([(q, t) for q in range(nq) for t in range(nt)], dtype=np.int32)
    return emissions, insert, transitions, offsets(lengths), lengths, residues, offsets(targets), targets, pairs


def score(kernel, data, width):
    scores = np.empty(len(data[-1]), dtype=np.int32)
    args = [x.ctypes.data for x in data] + [len(scores), width, scores.ctypes.data]
    wall, cpu = time.perf_counter(), time.process_time()
    kernel(*args)
    return scores, (time.perf_counter()-wall, time.process_time()-cpu)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("candidate", type=Path)
    p.add_argument("directory", type=Path)
    p.add_argument("--define", action="append", default=[])
    p.add_argument("--arch", choices=("native", "x86-64-v3"), default="native")
    args = p.parse_args()
    cpus = pin_cores(1)
    out = args.directory.resolve()
    out.mkdir()
    base, ref = compile_kernel(args.reference, out / "ref.so", [], arch=args.arch)
    variant, cand = compile_kernel(args.candidate, out / "candidate.so",
                                   ["-D"+d for d in args.define], arch=args.arch)
    kernels = [lib.batch_hmm_viterbi_multipair_avx2_c for lib in (base, variant)]
    trials = []
    for i, (nq, lo, hi, nt, band) in enumerate([
        (20, 0, 110, 101, 0), (10, 20, 800, 100, 1),
        (32, 100, 301, 100, 64), (20, 300, 701, 100, 64),
        (8, 750, 1501, 100, 64), (3, 1200, 2401, 64, 128)]):
        data = batch(nq, lo, hi, nt, 20261221+i, varying_insert=(i < 2))
        expected, _ = score(base.batch_hmm_viterbi_c, data, band)
        for kernel in kernels:
            np.testing.assert_array_equal(score(kernel, data, band)[0], expected)
        times = []
        for r in range(8):
            ab = [None, None]
            for arm in (r % 2, 1-r % 2):
                scores, ab[arm] = score(kernels[arm], data, band)
                np.testing.assert_array_equal(scores, expected)
            times.append(ab)
        row = dict(pairs=nq*nt, lengths=[lo, hi], band=band, paired_wall_cpu=times)
        for j, label in enumerate(("wall_ratio", "cpu_ratio")):
            row[label] = statistics.median(b[j]/a[j] for a, b in times)
        trials.append(row)
        print(nq, lo, hi, nt, band, row["wall_ratio"], row["cpu_ratio"], flush=True)
    (out / "report.json").write_text(json.dumps(dict(reference=ref, candidate=cand,
                                                      cpus=cpus, trials=trials), indent=2))


if __name__ == "__main__":
    main()
