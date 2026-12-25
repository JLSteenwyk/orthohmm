"""R008: full-input, label-blind diagonal candidate search, stored separately from frozen hits."""
import argparse
import ctypes as ct
import os
from pathlib import Path
import time

import numpy as np

from common import HERE, REC, WORKING, digest, frozen, task_cpus, timed, verify, write
from orthohmm.search import engine as en
from orthohmm.search.sequences import SpeciesSequences


def bind(libpath):
    c = ct.CDLL(str(libpath)).top_seeds
    i, p = ct.c_int32, ct.c_void_p
    c.argtypes = (i, p, p, p, i, p, p, p, p, i, i, i, p)
    c.restype = i
    return c


def select(fn, q, db, idx, topk, cpus):
    n, m = len(q.ids), len(db.ids)
    if (idx.k != 4 or idx.alpha_size != 20 or idx.kmer_entries.dtype != np.int64
            or len(idx.kmer_freqs) != 160000 or idx.kmer_offsets[-1] != len(idx.kmer_entries)):
        raise ValueError("Requires full k=4 positional postings")
    args = [q.flat_sequences, q.offsets, q.lengths, db.lengths, idx.kmer_offsets, idx.kmer_entries, idx.kmer_freqs]
    kinds = (np.uint8, np.int64, np.int32, np.int32, np.int64, np.int64, np.int32)
    if any(a.dtype != k or not a.flags.c_contiguous for a, k in zip(args, kinds)):
        raise ValueError("Mismatched layout")
    data = np.full((n, topk, 4), -1, np.int32)
    p = [a.ctypes.data for a in args]
    if fn(n, *p[:3], m, *p[3:], idx.freq_threshold, topk, cpus, data.ctypes.data) != 0:
        raise RuntimeError("Cannot rank seeds")
    return data


def stack(sets):
    names = [gene for d in sets for gene in d.ids]
    lens = np.concatenate([d.lengths for d in sets])
    return SpeciesSequences("all", names, np.concatenate([d.flat_sequences for d in sets]),
                            np.cumsum(lens, dtype=np.int64)-lens, lens)


def evaluate(query, target, data, threads):
    q, k = np.nonzero(data[:, :, 0] >= 0)
    t = data[q, k, 0]
    offsets = np.cumsum(np.bincount(q, minlength=len(query.ids)), dtype=np.int64)
    offsets = np.concatenate(([0], offsets))
    out = np.empty(len(q), np.int32)
    matrix = en.get_matrix("BLOSUM62")
    bg = en.get_background_freqs("BLOSUM62")
    for first, end in en._query_blocks(query, offsets, False):
        subset = slice(offsets[first], offsets[end])
        if subset.stop == subset.start:
            continue
        a, b = query.offsets[first], query.offsets[end-1]+query.lengths[end-1]
        seqs = SpeciesSequences("all", query.ids[first:end], query.flat_sequences[a:b],
                                query.offsets[first:end]-a, query.lengths[first:end])
        pairs = np.column_stack((q[subset]-first, t[subset])).astype(np.int32)
        out[subset] = en._score_block(seqs, target, pairs, matrix, bg, 64, threads, False)
    e = en.batch_estimate_evalues(out, query.lengths[q], int(target.lengths.sum()), *en.get_ka_params("BLOSUM62"))
    keep = e < 1e-4
    return q[keep], t[keep], k[keep], out[keep], len(q)


def search(name, dest, topk, libpath):
    dest.mkdir(parents=True)
    verify()
    cpu = task_cpus()
    fn = bind(libpath)
    clock = {}
    with timed(clock, "load"):
        run = frozen(name, "seq")
        chk = run / "out" / WORKING / "high_sensitivity_checkpoint"
        names = (chk / "gene_names.txt").read_text().splitlines()
        ids = {k: i for i, k in enumerate(names)}
        files = sorted((run / "input").iterdir())
        sets = [SpeciesSequences.from_fasta(f, f.name) for f in files]
        query = stack(sets)
        global_q = np.array([ids[k] for k in query.ids], np.int32)
        if not np.array_equal(np.sort(global_q), np.arange(len(ids))):
            raise ValueError("Nonbijective ownership")
    totals = dict(index=0., rank=0., hmm=0., candidates=0, significant=0)
    inventory = {}
    for i, db in enumerate(sets):
        a = time.monotonic()
        target = np.array([ids[k] for k in db.ids], np.int32)
        idx = en.prepare_kmer_index(db, k=4, use_reduced_alphabet=False)
        b = time.monotonic()
        data = select(fn, query, db, idx, topk, cpu)
        c = time.monotonic()
        del idx
        q, t, k, score, count = evaluate(query, db, data, cpu)
        d = time.monotonic()
        filename = dest / f"block{i:03}.npz"
        norm = score / np.sqrt(query.lengths[q].astype(np.float64)*db.lengths[t])
        np.savez(filename, x=global_q[q], y=target[t], rank=(k+1).astype(np.uint8), score=norm,
                 support=data[q, k, 1:])
        inventory[filename.name] = dict(sha=digest(filename), file=db.species_file, input=digest(files[i]),
                            candidates=count, significant=len(q), index=b-a, rank=c-b, hmm=d-c)
        for key in totals:
            totals[key] += inventory[filename.name][key]
        print(i, db.species_file, count, len(q), "index/rank/hmm", round(b-a, 2), round(c-b, 2),
              round(d-c, 2), flush=True)
        del data
    report = dict(dataset=name, topk=topk, job=os.environ["SLURM_JOB_ID"], cpu=cpu,
                  code=digest(__file__), c=digest(HERE / "rescue_rank.c"), lib=digest(libpath),
                  checkpoint=digest(chk / "manifest.json"), files=inventory, totals=totals, times=clock)
    write(dest / "manifest.json", report)
    print(totals)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=["ob", "three", "qfo"])
    p.add_argument("run")
    p.add_argument("--lib", type=Path, default=REC / "rank1.so")
    p.add_argument("--topk", type=int, default=4)
    args = p.parse_args()
    search(args.dataset, REC / "results" / args.run, args.topk, args.lib)
