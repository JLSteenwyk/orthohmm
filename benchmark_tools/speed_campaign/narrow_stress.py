"""Compare heterogeneous narrow-lane batches with the frozen scalar recurrence."""
import argparse
import json
from pathlib import Path

import numpy as np

from kernel_trial import compile_kernel, score
from profile_cli import pin_cores


def stress_data(rng, trial):
    length = int(rng.choice([1, 50, 51, 67, 80, 153, 260, 421]))
    nt = int(rng.choice([32, 33, 64, 67, 89, 100]))
    lens = rng.integers(0, 790, nt, dtype=np.int32)
    if trial % 3:
        lens.sort()
    if trial % 11 == 0:
        lens[:32] = 0
    transition = rng.integers(-60, 1, 7, dtype=np.int32)
    transition[0] = 0
    if trial % 5 == 0:
        transition[1:] = rng.choice([-32767, -1000, -3, 0], 6)
    if trial % 7 == 0:
        transition[5] = 3
    insert = np.full(20, -1, dtype=np.int8)
    if trial % 13 == 0:
        insert[7] = 3
    emissions = rng.integers(-128, 128, (length, 20), dtype=np.int8)
    seqs = rng.integers(0, 23, int(lens.sum()), dtype=np.uint8)
    if trial % 9 == 0:
        emissions.fill(127)
        seqs.fill(0)
    pairs = np.column_stack((np.zeros(nt, dtype=np.int32), np.arange(nt, dtype=np.int32)))
    return (emissions, insert, transition, np.zeros(1, dtype=np.int64),
            np.array([length], dtype=np.int32), seqs, lens.cumsum(dtype=np.int64)-lens, lens, pairs)


def byte_cases():
    """Exercise full and partial tiles, replanning, and wide fallbacks."""
    rng = np.random.default_rng(515325)
    for n in (33, 47, 63, 64, 65, 96, 128, 192, 256, 257):
        for width in (1, 64, 127, 128, 255, 256, 511):
            length = int(rng.choice([51, 127, 255, 256, 401]))
            lens = rng.integers(220, 800, n, dtype=np.int32)
            lens[:13] = [0, 1, 253, 254, 255, 256, 509, 510, 511, 512, 764, 765, 766]
            if width == 64:
                lens[-2:] = [32767, 32768]
            if n % 2 == 0 or width == 64:
                lens.sort()
            offsets = lens.cumsum(dtype=np.int64) - lens
            seqs = rng.integers(0, 22, int(lens.sum()), dtype=np.uint8)
            seqs[::53] = 255
            seqs[::79] = 64
            emissions = rng.integers(-8, 6, (length, 20), dtype=np.int8)
            emissions[:, 0] = 3
            if n >= 128:
                seqs[offsets[64]:offsets[64 + (width % 3) + 11]] = 0
            tr = np.array([0, -12, -12, -1, -3, -1, -3], dtype=np.int32)
            tr[rng.choice([1, 2, 4, 6])] = rng.choice([-129, -128, -127, -126, -3])
            pairs = np.column_stack((np.zeros(n, dtype=np.int32), np.arange(n, dtype=np.int32)))
            yield width, (emissions, np.full(20, -1, dtype=np.int8), tr,
                          np.zeros(1, dtype=np.int64), np.array([length], dtype=np.int32),
                          seqs, offsets, lens, pairs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("reference", "candidate", "dest"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--arch", choices=("native", "x86-64-v3"), default="native")
    parser.add_argument("--byte", action="store_true", help="Also check tile and lane boundaries")
    args = parser.parse_args()
    pin_cores(1)
    args.dest.mkdir()
    ref, before = compile_kernel(args.reference, args.dest/"ref.so", [], arch=args.arch)
    variant, after = compile_kernel(args.candidate, args.dest/"new.so", [], arch=args.arch)
    avx2 = args.arch == "x86-64-v3"
    if variant.hmm_multipair_width() not in ((16,) if avx2 else (32, 64)):
        raise ValueError("Narrow backend missing")
    rng = np.random.default_rng(708325)
    total = 0
    for trial in range(320):
        data = stress_data(rng, trial)
        band = int(rng.choice([0, 1, 2, 4, 32, 64, 127, 900]))
        expected, _ = score(ref.batch_hmm_viterbi_c, data, band)
        actual, _ = score(variant.batch_hmm_viterbi_multipair_avx2_c, data, band)
        np.testing.assert_array_equal(expected, actual, err_msg=f"trial {trial}, band {band}")
        total += len(actual)
    if args.byte:
        if not avx2 and variant.hmm_multipair_width() != 64:
            raise ValueError("Byte backend missing")
        for band, data in byte_cases():
            expected, _ = score(ref.batch_hmm_viterbi_c, data, band)
            actual, _ = score(variant.batch_hmm_viterbi_multipair_avx2_c, data, band)
            np.testing.assert_array_equal(expected, actual, err_msg=f"pairs {len(actual)}, band {band}")
            total += len(actual)
    result = dict(pairs=total, reference=before["source"], candidate=after["source"])
    print(json.dumps(result))


if __name__ == "__main__":
    main()
