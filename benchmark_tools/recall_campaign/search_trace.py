"""R003. Re-score reference pairs in both directions against intact target databases.

All membership probes here are retrospective. No reference data enter production.
"""
import argparse
import os

import numpy as np
from numba import njit

from common import REC, digest, task_cpus, timed, verify, write
from orthohmm.search import engine as en
from orthohmm.search.prefilter import is_c_prefilter_available
from orthohmm.search.sequences import SpeciesSequences
from reference import Dataset


@njit(cache=True)
def occurrences(qflat, qo, ql, tflat, to, tl, pairs, frequencies, threshold):
    # Reproduce posting multiplicity for just the requested query-target keys.
    seen = np.zeros(160000, np.int32)
    result = np.zeros((len(pairs), 2), np.int64)
    for i in range(len(pairs)):
        a, b = pairs[i]
        for phase in range(3):
            if phase == 1:
                seq, start, length = tflat, to[b], tl[b]
            else:
                seq, start, length = qflat, qo[a], ql[a]
            for pos in range(start, start+length-3):
                key = 0
                for j in range(4):
                    r = seq[pos+j]
                    if r >= 20:
                        key = -1
                        break
                    key = key*20 + r
                if key < 0:
                    continue
                if phase == 0:
                    seen[key] += 1
                elif phase == 1:
                    result[i, 0] += seen[key]
                    if frequencies[key] <= threshold:
                        result[i, 1] += seen[key]
                else:
                    seen[key] = 0
    return result


def take(seqs):
    lens = np.array(list(map(len, seqs)), np.int32)
    return SpeciesSequences("probe", [str(i) for i in range(len(lens))],
                            np.concatenate(seqs), np.cumsum(lens, dtype=np.int64) - lens, lens)


def directions(data):
    keys = np.unique(np.concatenate([ref.keys[ref.present] for ref in data.refs]))
    x, y = np.divmod(keys, data.n)
    return np.concatenate((x, y)), np.concatenate((y, x))


def hit_trace(checkpoint, sp, x, y):
    """Require complete direct overlap with the significant-hit files.

    Preserve first-hit tie resolution over the full search; report one-way
    and reciprocal best partners and the two endpoint thresholds.
    """
    n, ns = len(sp), int(sp.max()) + 1
    q, t, s = (np.load(checkpoint / ("hit_" + k + ".npy"), mmap_mode="r")
               for k in ("queries", "targets", "scores"))
    watched = np.zeros(n, bool)
    watched[x] = True
    best = np.full((n, ns), -np.inf, np.float64)
    partner = np.full((n, ns), -1, np.int32)
    probes, order = np.unique(x*n+y, return_index=True)
    if len(probes) != len(x):
        raise ValueError("Repeated probe")
    found = np.full(len(x), -1., np.float64)
    for i in range(0, len(q), 1000000):
        a, b, w = (v[i:i+1000000] for v in (q, t, s))
        ok = a != b
        a, b, w = a[ok], b[ok], w[ok]
        keys = a.astype(np.int64)*ns + sp[b]
        np.maximum.at(best.ravel(), keys, w)
        # Species-pair blocks may straddle two chunks. Fill tie winners in a
        # separate ordered pass below, after all global maxima are known.
        mask = watched[a] & watched[b]
        kk = a[mask].astype(np.int64)*n + b[mask]
        idx = np.minimum(np.searchsorted(probes, kk), len(probes)-1)
        hit = probes[idx] == kk
        found[order[idx[hit]]] = w[mask][hit]
    for i in range(0, len(q), 1000000):
        a, b, w = (v[i:i+1000000] for v in (q, t, s))
        keys = a.astype(np.int64)*ns + sp[b]
        wins = np.flatnonzero((a != b) & (w == best.ravel()[keys]) & (partner.ravel()[keys] < 0))
        slots, first = np.unique(keys[wins], return_index=True)
        partner.ravel()[slots] = b[wins[first]]
    threshold = np.full(n, np.inf)
    for j in range(ns):
        a = np.flatnonzero(partner[:, j] >= 0)
        b = partner[a, j]
        mutual = partner[b, sp[a]] == a
        a, b = a[mutual], b[mutual]
        threshold[a] = np.minimum(threshold[a], (best[a, j]+best[b, sp[a]])/2)
    return dict(found=found, best=best[x, sp[y]], winner=partner[x, sp[y]] == y,
                threshold=threshold)


def trace(dataset, dest):
    dest.mkdir(parents=True)
    verify()
    cpu, clock = task_cpus(), {}
    if not en.is_c_available() or not is_c_prefilter_available():
        raise RuntimeError("Native paths required for matched tracing")
    with timed(clock, "mapping"):
        data = Dataset(dataset)
        x, y = directions(data)
        genes = set(x.tolist())
        selected = {}
        targets = []
        lengths = np.zeros(data.n, np.int32)
        entropy = np.full(data.n, np.nan)
        unknown = np.zeros(data.n, np.int32)
        for file in sorted((data.root / "input").iterdir()):
            db = SpeciesSequences.from_fasta(file, file.name)
            ids = np.array([data.ids[k] for k in db.ids])
            taxa = np.unique(data.sp[ids])
            if len(taxa) != 1 or (lengths[ids] != 0).any():
                raise ValueError("Ambiguous ownership")
            lengths[ids] = db.lengths
            for i in np.flatnonzero(np.isin(ids, x)):
                seq = db.get_sequence(i)
                selected[ids[i]] = seq.copy()
                p = np.bincount(seq) / len(seq)
                entropy[ids[i]] = -(p[p > 0] * np.log2(p[p > 0])).sum()
                unknown[ids[i]] = (seq >= 20).sum()
            targets.append((file, taxa[0]))
        if (lengths <= 0).any() or set(selected) != genes:
            raise ValueError("Parsing loss or empty sequences")
    with timed(clock, "hits"):
        evidence = hit_trace(data.checkpoint, data.sp, x, y)
    matrix = en.get_matrix("BLOSUM62")
    bg = en.get_background_freqs("BLOSUM62")
    params = en.get_ka_params("BLOSUM62")
    count = np.full((len(x), 2), -1, np.int64)
    raw = np.zeros(len(x), np.int32)
    rank = np.zeros(len(x), np.int32)
    evalue = np.full(len(x), np.nan)
    with timed(clock, "direct"):
        for file, taxon in targets:
            rows = np.flatnonzero(data.sp[y] == taxon)
            if not len(rows):
                continue
            db = SpeciesSequences.from_fasta(file, file.name)
            idx = en.prepare_kmer_index(db, k=4, use_reduced_alphabet=False, target_only=True)
            local = {data.ids[g]: i for i, g in enumerate(db.ids)}
            order = rows[np.argsort(x[rows], kind="stable")]
            queries, first = np.unique(x[order], return_index=True)
            print(file.name, len(rows), len(queries), flush=True)
            for start in range(0, len(queries), 512):
                stop = min(start+512, len(queries))
                ii = order[first[start]:first[stop] if stop < len(queries) else None]
                qids = queries[start:stop]
                q = take([selected[g] for g in qids])
                pairs = np.column_stack((np.searchsorted(qids, x[ii]), [local[g] for g in y[ii]])).astype(np.int32)
                count[ii] = occurrences(q.flat_sequences, q.offsets, q.lengths, db.flat_sequences,
                                        db.offsets, db.lengths, pairs, idx.kmer_freqs, idx.freq_threshold)
                args = dict(k=4, use_reduced_alphabet=False, min_total_hits=4, min_diag_hits=1,
                            diag_bin_width=10, n_threads=cpu, sub_matrix=matrix, prepared_index=idx)
                all_ids, all_ptr = en.prefilter_candidates(q, db, max_candidates_per_query=5000, **args)
                ids, ptr = en.prefilter_candidates(q, db, max_candidates_per_query=100, **args)
                for j in range(len(qids)):
                    if not np.array_equal(ids[ptr[j]:ptr[j+1]], all_ids[all_ptr[j]:all_ptr[j+1]][:100]):
                        raise ValueError("Prefix mismatch")
                for k, (a, b) in enumerate(pairs):
                    match = np.flatnonzero(all_ids[all_ptr[a]:all_ptr[a+1]] == b)
                    if len(match):
                        rank[ii[k]] = int(match[0])+1
                raw[ii] = en._score_block(q, db, pairs, matrix, bg, 64, cpu, False)
                evalue[ii] = en.batch_estimate_evalues(raw[ii], lengths[x[ii]], int(db.lengths.sum()), *params)
    hit = (rank > 0) & (rank <= 100) & (evalue < .0001)
    norm = raw / np.sqrt(lengths[x].astype(float)*lengths[y])
    np.savez(dest / "trace.npz", x=x, y=y, lengths=lengths, entropy=entropy, unknown=unknown,
             shared=count[:, 0], usable=count[:, 1], rank=rank, raw=raw, evalue=evalue, **evidence)
    if ((count[:, 1] < 4) & (rank > 0)).any() or (count < 0).any() or np.isnan(evalue).any():
        raise ValueError("Incomplete or inconsistent phase A")
    if not np.array_equal(hit, evidence["found"] > 0) or not np.array_equal(norm[hit], evidence["found"][hit]):
        raise ValueError(("Hit mismatch", (hit != (evidence["found"] > 0)).sum(),
                          (norm[hit] != evidence["found"][hit]).sum()))
    result = dict(dataset=dataset, job=os.environ["SLURM_JOB_ID"], directions=len(x), matched_hits=int(hit.sum()),
                  wall=clock, cpus=cpu, trace=digest(dest / "trace.npz"), code=digest(__file__),
                  checkpoint=digest(data.checkpoint / "manifest.json"))
    write(dest / "verified.json", result)
    print(result, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=["ob", "three", "qfo"])
    p.add_argument("run")
    args = p.parse_args()
    trace(args.dataset, REC / "results" / args.run)
