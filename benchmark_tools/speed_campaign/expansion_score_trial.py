"""Compare expansion score paths on the same observed candidate and member pairs."""
import argparse
from pathlib import Path


def main():
    import json
    from unittest.mock import patch
    import numpy as np
    from kernel_trial import compile_kernel, score
    from expansion_trial import trial
    from orthohmm.search import profile_expansion as expansion
    from profile_cli import pin_cores

    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("profile", "baseline", "candidate", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--cores", type=int, required=True)
    args = parser.parse_args()
    pin_cores(args.cores)
    args.out.mkdir()
    builds = [compile_kernel(path, args.out / f"{i}.so", [])
              for i, path in enumerate((args.baseline, args.candidate))]
    results = []

    def measure(em, ins, tr, off, lens, db, pairs, band, cpu):
        tlen = db.lengths[pairs[:, 1]]
        order = np.lexsort((tlen, pairs[:, 0]))
        counts = np.bincount(pairs[:, 0])
        data = (em, ins, tr, off, lens, db.flat_sequences, db.offsets, db.lengths, pairs[order])
        assert cpu == args.cores and all(a.flags.c_contiguous for a in data)
        expected = None
        times = []
        for r in range(4):
            row = [None, None]
            for arm in (r % 2, 1-r % 2):
                lib = builds[arm][0]
                lib.hmm_set_num_threads(cpu)
                actual, row[arm] = score(lib.batch_hmm_viterbi_multipair_avx2_c, data, band)
                if expected is None:
                    expected = actual
                np.testing.assert_array_equal(actual, expected)
            times.append(row)
        results.append(dict(pairs=len(pairs), large=int(counts[counts>256].sum()),
                            largest=int(counts.max()), times=times))
        out = np.empty_like(expected)
        out[order] = expected
        return out

    with patch.object(expansion, "_score_profile_pairs", measure):
        trial(args.profile, args.out/"replay", args.cores, args.cores)
    if len(results) != 2:
        raise ValueError("Expected candidate and self-threshold scoring")
    report = dict(sources=[meta["source"] for _, meta in builds], cores=args.cores, rows=results)
    (args.out/"report.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report))


if __name__ == "__main__":
    main()
