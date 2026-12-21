"""Differential test of the guarded native diagonal extension vs. scalar C."""
import argparse
import ctypes
import json
from pathlib import Path
import subprocess

import numpy as np
from profile_cli import digest, pin_cores


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--pairs", type=int, default=50000)
    parser.add_argument("--packed", action="store_true",
                        help="Exercise symmetric four-bit matrices and near misses")
    args = parser.parse_args()
    cpus = pin_cores(1)
    code = """
    #include "kmer_prefilter.c"
    int check(const uint8_t *q, int nq, const uint8_t *t, int nt, const int8_t *m) {
        int8_t scores[SCORE_BYTES];
        prepare_scores(scores, m);
        int ref = nq <= nt ? extend_interleaved(q,t,nq,nt-nq,256,1,scores)
                           : extend_interleaved(t,q,nt,nq-nt,1,256,scores);
        int score = extend_bytes(q,nq,t,nt,scores+BYTE_TABLE);
        if (ungapped_extend_3diag(q,nq,t,nt,scores) != ref) return -1;
        if (score != (ref >= 127 ? 127 : ref)) return -2;
        return score;
    }
    """
    args.output.mkdir()
    library = args.output/"extension.so"
    subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fopenmp", "-fPIC",
                    "-I", str(args.source.parent), "-x", "c", "-", "-o", str(library)],
                   input=code, text=True, check=True)
    check = ctypes.CDLL(str(library.resolve())).check
    check.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p]
    check.restype = ctypes.c_int
    rng = np.random.default_rng(75423)
    saturated = 0
    for case in range(args.pairs):
        # Include long negative runs, ambiguous residues and asymmetric matrices.
        lo, hi = [(-8, 6), (-128, 128), (-128, 12), (-6, 7), (-1, 3)][case % 5]
        m = rng.integers(lo, hi, size=(20, 20), dtype=np.int8)
        if args.packed:
            m = rng.integers(-4, (4, 6, 12)[(case // 8) % 3], size=(20, 20), dtype=np.int8)
            m[0, 0] = -4
            m[19, 19] = 11
            m = np.tril(m) + np.tril(m, -1).T
            if case % 8 == 5:
                m[19, 19] = 12
            elif case % 8 == 6:
                m[0, 0] = -5
            elif case % 8 == 7:
                m[7, 2], m[2, 7] = -4, 11
        n, k = rng.integers(1, 2049, size=2)
        alphabet = (20, 22, 256)[case % 3]
        q = rng.integers(0, alphabet, size=n, dtype=np.uint8)
        t = rng.integers(0, alphabet, size=k, dtype=np.uint8)
        score = check(q.ctypes.data, n, t.ctypes.data, k, m.ctypes.data)
        if score < 0:
            raise ValueError(f"Mismatch {score} in case {case}")
        saturated += score == 127
    print(json.dumps(dict(cpus=cpus, source=digest(args.source), pairs=args.pairs, packed=args.packed,
                          saturated=saturated)))


if __name__ == "__main__":
    main()
