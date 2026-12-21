"""Which significant initial HMM hits would a smaller shortlist remove?"""
import argparse
import json
from pathlib import Path

import numpy as np

from orthohmm.search.engine import search_species_pair_indexed
from orthohmm.search.sequences import SpeciesSequences
from prefilter_trial import subset
from profile_cli import inputs, pin_cores


def contrast(reference, smaller, n, cap):
    sizes = np.bincount(reference.query_indices, minlength=n)
    ends = sizes.cumsum()
    ranks = np.arange(len(reference.scores)) - np.repeat(ends-sizes, sizes)
    kept = ranks < cap
    if not np.array_equal(reference.query_indices, np.repeat(np.arange(n), sizes)):
        raise ValueError("Non-contiguous query runs")
    for field in ("query_indices", "target_indices", "evalues", "scores"):
        expected = getattr(reference, field)[kept]
        actual = getattr(smaller, field)
        if (actual.dtype != expected.dtype or actual.shape != expected.shape
                or actual.tobytes() != expected.tobytes()):
            raise ValueError("Non-prefix result: "+field)
    hits = reference.evalues < 1e-4
    total = np.bincount(reference.query_indices[hits], minlength=n)
    lost = np.bincount(reference.query_indices[hits & ~kept], minlength=n)
    return dict(candidates=len(kept), skipped=int((~kept).sum()), hits=int(total.sum()),
                lost=int(lost.sum()), queries_losing_hits=int((lost>0).sum()),
                queries_losing_all=int(((lost>0) & (total==lost)).sum()))


def sample_inputs(source, a, b, n):
    part = subset(SpeciesSequences.from_fasta(str(source/a), a), n)
    seqs = [part.get_sequence(i) for i in range(part.num_sequences)]
    query = SpeciesSequences(a, part.ids, np.concatenate(seqs),
                             part.lengths.cumsum(dtype=np.int64)-part.lengths, part.lengths)
    target = SpeciesSequences.from_fasta(str(source/b), b)
    return query, target


def sample(source, a, b, n):
    query, target = sample_inputs(source, a, b, n)

    def search(cap):
        return search_species_pair_indexed(query, target, "BLOSUM62",
            kmer_k=4, min_total_hits=4, max_candidates_per_query=cap, n_threads=4)
    return dict(query=a, target=b, n=query.num_sequences,
                **contrast(search(100), search(50), query.num_sequences, 50))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--count", type=int, default=960)
    args = p.parse_args()
    pin_cores(4)
    for size in (3, 12):
        source, files = inputs(args.archive, size)
        a, b = sorted(files)[:2]
        for q, t in ((a,b), (b,a)):
            print(json.dumps(sample(source,q,t,args.count)), flush=True)
