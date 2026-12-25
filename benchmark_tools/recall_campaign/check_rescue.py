"""Validate R008 scores against frozen directed hits and independent diagnostic probes."""
import argparse
import os

import numpy as np

from common import REC, WORKING, digest, frozen, read, timed, write
from reference import Dataset
from report import table
from stages import checked


def find(keys, order, requested):
    i = np.minimum(len(keys)-1, np.searchsorted(keys, requested))
    equal = keys[i] == requested
    return equal, order[i[equal]]


def unique_order(k):
    order = k.argsort()
    keys = k[order]
    if (np.diff(keys) <= 0).any():
        raise ValueError("Duplicate hit")
    return keys, order


def check(d, dest, clock):
    base = REC / f"results/R008-{d.name}"
    audit = read(base / "manifest.json")
    if digest(frozen(d.name, "seq") / "out" / WORKING / "high_sensitivity_checkpoint/gene_names.txt") != digest(
            d.checkpoint / "gene_names.txt"):
        raise AssertionError("Mismatched sequence order")
    with timed(clock, "frozen"):
        q, t, w = [np.load(d.checkpoint / f"hit_{k}.npy", mmap_mode="r")
                   for k in ("queries", "targets", "scores")]
        keys, order = unique_order(q.astype(np.int64)*d.n + t)
        probe = checked(REC / f"results/R003-{d.name}", "trace.npz", "trace")
        rank = np.load(REC / f"results/R007-{d.name}/evidence.npz")
        a, b, lengths = probe["x"], probe["y"], probe["lengths"]
        norm = probe["raw"] / np.sqrt(lengths[a].astype(float)*lengths[b])
        sample, psort = unique_order(a*d.n + b)
        probe_rank = np.zeros(len(a), np.int32)
        stats = rank["stats"]
    with timed(clock, "compare"):
        results = []
        taxons = set()
        novel = {}
        for name, record in sorted(audit["files"].items()):
            if record["sha"] != digest(base/name):
                raise ValueError("Changed R008 input")
            block = np.load(base/name)
            x, y, score, placement = [block[k] for k in ("x","y","score","rank")]
            if not len(x) or len(x) != record["significant"]:
                raise ValueError("Missing hits")
            taxon, = set(np.unique(d.sp[y]))
            if taxon in taxons:
                raise ValueError("Reused taxon")
            taxons.add(taxon)
            current = x.astype(np.int64)*d.n+y
            unique_order(current)
            same, hit = find(keys, order, current)
            selected, ix = find(sample, psort, current)
            if not np.array_equal(score[same], w[hit]):
                raise ValueError("Baseline hit disagreement")
            if not (np.array_equal(norm[ix], score[selected]) and (probe["evalue"][ix]<1e-4).all()
                    and np.array_equal(stats[ix], block["support"][selected])):
                raise ValueError("Independent probe mismatch")
            if not np.array_equal(same[selected], probe["found"][ix] > 0):
                raise ValueError("Inconsistent overlap")
            probe_rank[ix] = placement[selected]
            for k in ("x","y","score","rank","support"):
                novel.setdefault(k, []).append(block[k][~same])
            results.append(dict(file=name, total=len(x), unchanged=int(same.sum()),
                novel=int((~same).sum()), checked=int(selected.sum()), probe_novel=int((~same & selected).sum())))
    if len(taxons) != len(set(d.sp.tolist())):
        raise AssertionError("Missing taxa")
    with timed(clock, "coverage"):
        k = audit["topk"]
        ranks = rank["ranks"][:, -1]
        guaranteed = (stats[:, 0] >= 4) & (ranks > 0) & (ranks <= k) & (probe["evalue"]<1e-4)
        if (guaranteed & (probe_rank == 0)).any():
            raise ValueError("Missed guaranteed hit")
        np.savez(dest/"novel.npz", **{k:np.concatenate(v) for k,v in novel.items()})
        np.save(dest/"probe_rank.npy", probe_rank)
        table(dest/"overlap.tsv", results)
        rows = []
        n = len(a)//2
        for r in d.refs:
            take = np.searchsorted(a[:n]*d.n + b[:n], r.keys)
            for cap in range(1, k+1):
                old = probe["found"]>0
                keep = (probe_rank>0) & (probe_rank<=cap)
                add = (keep[take] | keep[take+n]) & ~(old[take] | old[take+n]) & r.eligible
                rows.append(dict(endpoint=r.name, cap=cap, positives=int((add & r.positive).sum()),
                    negatives=int((add & ~r.positive).sum()) if r.macro else None))
        table(dest/"opportunity.tsv", rows)
        print(rows)
    sums = {k:sum(r[k] for r in results) for k in list(results[0])[1:]}
    print(sums)
    write(dest / "verified.json", dict(job=os.environ["SLURM_JOB_ID"], dataset=d.name, clock=clock,
        script=digest(__file__), rank_receipt=digest(base/"manifest.json"), counts=sums,
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=["ob","three","qfo"])
    p.add_argument("run")
    args = p.parse_args()
    clock = {}
    dest = REC / f"results/{args.run}"
    dest.mkdir(parents=True)
    with timed(clock,"data"):
        d = Dataset(args.dataset)
    check(d, dest, clock)
