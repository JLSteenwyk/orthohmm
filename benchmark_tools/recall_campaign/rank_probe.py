"""R007: evaluate additional k-mer priority channels on reference-bearing query blocks.

Diagnostic replay only. Every target participates, including unlabeled competitors.
"""
import argparse
import os

from numba import njit
import numpy as np

from common import REC, digest, timed, verify, write
from search_trace import en, SpeciesSequences, take
from stages import checked
from reference import Dataset
from report import table

METHODS = ("count", "normalized", "distinct_position", "diagonal", "combined")


@njit(cache=True)
def rank_candidates(qflat, qo, ql, tlen, ptr, postings, freq, threshold, pairs):
    n = len(tlen)
    result = np.zeros((len(pairs), 5), np.int32)
    stats = np.zeros((len(pairs), 3), np.int32)
    denominator = np.sqrt(tlen.astype(np.float64) + 40.)
    count = np.zeros(n, np.int32)
    distinct = np.zeros(n, np.int32)
    consistent = np.zeros(n, np.int32)
    lastq = np.empty(n, np.int32)
    lastt = np.empty(n, np.int32)
    scores = np.zeros((n, 5))
    query = -1
    for idx in range(len(pairs)):
        a, b = pairs[idx]
        if a != query:
            query = a
            count[:] = 0
            distinct[:] = 0
            consistent[:] = 0
            lastq[:] = -1
            for pos in range(ql[a]-3):
                key = 0
                for j in range(4):
                    r = qflat[qo[a]+pos+j]
                    if r >= 20:
                        key = -1
                        break
                    key = key*20+r
                if key < 0 or freq[key] > threshold:
                    continue
                for k in range(ptr[key], ptr[key+1]):
                    t = postings[k] >> 32
                    u = postings[k] & 4294967295
                    count[t] += 1
                    if lastq[t] == pos:
                        continue
                    distinct[t] += 1
                    if lastq[t] >= 0 and u > lastt[t] and abs((pos-lastq[t])-(u-lastt[t])) <= 8:
                        consistent[t] += 1
                    lastq[t] = pos
                    lastt[t] = u
            for t in range(n):
                scores[t, 0] = count[t]
                scores[t, 1] = count[t]/denominator[t]
                scores[t, 2] = distinct[t]/denominator[t]
                scores[t, 3] = consistent[t]
                scores[t, 4] = (4*consistent[t] + distinct[t])/denominator[t]
        stats[idx, 0], stats[idx, 1], stats[idx, 2] = count[b], distinct[b], consistent[b]
        for j in range(5):
            v = scores[b, j]
            if v <= 0:
                continue
            rank = 1
            for t in range(n):
                if scores[t, j] > v or (scores[t, j] == v and t < b):
                    rank += 1
            result[idx, j] = rank
    return result, stats


def report(d, trace, ranks, stats):
    n = len(trace["x"])//2
    keys = trace["x"][:n]*d.n + trace["y"][:n]
    significant = trace["evalue"] < .0001
    current = trace["found"] > 0
    for ref in d.refs:
        ix = np.searchsorted(keys, ref.keys)
        eligible = ref.eligible & ref.positive
        def count(mask):
            return int((eligible & (mask[ix] | mask[ix+n])).sum())
        for j, name in enumerate(METHODS):
            for k in (1, 4, 8, 16, 100):
                proposed = (ranks[:, j] > 0) & (ranks[:, j] <= k)
                for floor in (2, 4) if j == 4 else (4,):
                    keep = proposed & (stats[:, 0] >= floor) & significant
                    yield dict(endpoint=ref.name, method=name, k=k, min_hits=floor, direct=count(current),
                               possible=count(significant), replace=count(keep), union=count(keep | current),
                               added=count(keep | current)-count(current),
                               added_negative=int((~ref.positive & ref.eligible & (keep[ix] | keep[ix+n])
                                                    & ~(current[ix] | current[ix+n])).sum()) if ref.macro else None)


def main(dataset, dest):
    dest.mkdir(parents=True)
    verify()
    clock = {}
    with timed(clock, "input"):
        d = Dataset(dataset)
        trace = checked(REC / f"results/R003-{dataset}", "trace.npz", "trace")
        x, y = trace["x"], trace["y"]
        wanted = set(x.tolist())
        selected, targets = {}, []
        for f in sorted((d.root / "input").iterdir()):
            db = SpeciesSequences.from_fasta(f, f.name)
            targets.append((f, d.sp[d.ids[db.ids[0]]]))
            for i, gene in enumerate(db.ids):
                if d.ids[gene] in wanted:
                    selected[d.ids[gene]] = db.get_sequence(i).copy()
    ranks, stats = np.zeros((len(x), 5), np.int32), np.zeros((len(x), 3), np.int32)
    with timed(clock, "probe"):
        for f, taxon in targets:
            rows = np.flatnonzero(d.sp[y] == taxon)
            if not len(rows):
                continue
            db = SpeciesSequences.from_fasta(f, f.name)
            idx = en.prepare_kmer_index(db, k=4, use_reduced_alphabet=False)
            local = {d.ids[g]: i for i, g in enumerate(db.ids)}
            order = rows[np.argsort(x[rows], kind="stable")]
            query, inverse = np.unique(x[order], return_inverse=True)
            print(f.name, len(query), flush=True)
            q = take([selected[g] for g in query])
            pairs = np.column_stack((inverse, [local[z] for z in y[order]])).astype(np.int32)
            ranks[order], stats[order] = rank_candidates(q.flat_sequences, q.offsets, q.lengths, db.lengths,
                idx.kmer_offsets, idx.kmer_entries, idx.kmer_freqs, idx.freq_threshold, pairs)
    if not np.array_equal(stats[:, 0], trace["usable"]):
        raise ValueError("Posting count mismatch")
    np.savez(dest / "evidence.npz", ranks=ranks, stats=stats)
    table(dest / "ranking.tsv", list(report(d, trace, ranks, stats)))
    write(dest / "verified.json", dict(job=os.environ["SLURM_JOB_ID"], dataset=dataset, clock=clock,
          script=digest(__file__), files={p.name: digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=["ob", "three", "qfo"])
    p.add_argument("run")
    args = p.parse_args()
    main(args.dataset, REC / "results" / args.run)
