"""Time native Viterbi kernels on length-sorted real candidate pairs."""
import argparse
import hashlib
import json
from pathlib import Path
import statistics

import numpy as np

from kernel_trial import compile_kernel, score
from prefilter_trial import FILTER_OPTIONS, subset
from profile_cli import inputs, pin_cores
from orthohmm.search.matrices import get_background_freqs, get_matrix
from orthohmm.search.prefilter import prefilter_candidates
from orthohmm.search.profile import build_profiles_batch
from orthohmm.search.sequences import SpeciesSequences


def assemble(query, target):
    matrix = get_matrix("BLOSUM62")
    ids, pointers = prefilter_candidates(query, target, **FILTER_OPTIONS,
                                        n_threads=1, sub_matrix=matrix)
    if not len(ids):
        raise ValueError("Empty candidate set")
    pairs = np.empty((len(ids), 2), dtype=np.int32)
    pairs[:, 0] = np.repeat(np.arange(query.num_sequences), np.diff(pointers))
    pairs[:, 1] = ids
    order = np.lexsort((target.lengths[ids], pairs[:, 0]))
    profiles = build_profiles_batch(query, matrix, get_background_freqs("BLOSUM62"))
    return (*profiles, target.flat_sequences, target.offsets, target.lengths, pairs[order])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "reference", "candidate", "dest"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--count", type=int, default=160)
    parser.add_argument("--threads", type=int, choices=(1, 4), default=1)
    parser.add_argument("--define", action="append", default=[])
    args = parser.parse_args()
    cpus = pin_cores(args.threads)
    out = args.dest.resolve()
    out.mkdir()
    ref, baseline = compile_kernel(args.reference, out / "ref.so", [])
    new, candidate = compile_kernel(args.candidate, out / "candidate.so",
                                    ["-D"+flag for flag in args.define])
    for lib, meta in ((ref, baseline), (new, candidate)):
        if hasattr(lib, "hmm_multipair_width"):
            meta["width"] = lib.hmm_multipair_width()
        lib.hmm_set_num_threads(args.threads)
    kernels = [lib.batch_hmm_viterbi_multipair_avx2_c for lib in (ref, new)]
    trials = []
    for size in (3, 12):
        source, files = inputs(args.archive, size)
        a, b = sorted(files)[:2]
        for first, second in ((a, b), (b, a)):
            sample = subset(SpeciesSequences.from_fasta(str(source/first), first), args.count)
            seqs = [sample.get_sequence(i) for i in range(sample.num_sequences)]
            query = SpeciesSequences(first, sample.ids, np.concatenate(seqs),
                                     sample.lengths.cumsum(dtype=np.int64)-sample.lengths,
                                     sample.lengths)
            target = SpeciesSequences.from_fasta(str(source/second), second)
            data = assemble(query, target)
            # The prefilter sets the OpenMP pool to one thread.
            ref.hmm_set_num_threads(1)
            expected, _ = score(ref.batch_hmm_viterbi_c, data, 64)
            ref.hmm_set_num_threads(args.threads)
            new.hmm_set_num_threads(args.threads)
            times = []
            for r in range(4):
                ab = [None, None]
                for arm in (r % 2, 1-r % 2):
                    scores, ab[arm] = score(kernels[arm], data, 64)
                    np.testing.assert_array_equal(scores, expected)
                times.append(ab)
            row = dict(query=first, target=second, nq=len(seqs), pairs=len(expected),
                       band=64, scores=hashlib.sha256(expected).hexdigest(),
                       paired_wall_cpu=times)
            for j, label in enumerate(("wall_ratio", "cpu_ratio")):
                row[label] = statistics.median(b[j]/a[j] for a, b in times)
            print(first, len(expected), row["wall_ratio"], row["cpu_ratio"], flush=True)
            trials.append(row)
    (out/"report.json").write_text(json.dumps(dict(reference=baseline, candidate=candidate,
                                                   settings=FILTER_OPTIONS,
                                                   cpus=cpus, trials=trials), indent=2))


if __name__ == "__main__":
    main()
