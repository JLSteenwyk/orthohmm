"""Score only new disjoint single-copy components; keep all prior predictions."""
import argparse
import itertools
import os
import resource
import time

import numpy as np

from common import REC, digest, read, timed, write
from core_repair import prepare, islands, rules
from reference import Dataset, contains, packed
from report import table
from scores import Outcome
from stages import checked


def append_calls(ref, before, additions):
    """Closure is exact for disjoint, unique-species isolated groups only."""
    membership = np.arange(ref.n, dtype=np.int32)
    extra_fp = set()
    for genes in additions:
        membership[list(genes)] = genes[0]
    predicted = before.pred | (ref.eligible & (membership[ref.x] == membership[ref.y]))
    if ref.macro:
        return Outcome(ref, pred=predicted, fp=set(np.flatnonzero(predicted & ~ref.positive).tolist()))
    if ref.name == "VGNC":
        extra_fp = ref.vgnc_negatives(pair for g in additions for pair in itertools.combinations(g, 2))
    else:
        extra_fp = ref.false_positives(predicted, groups=membership)
    if extra_fp & before.fp:
        raise ValueError("Added predictions were not isolated")
    return Outcome(ref, pred=predicted, fp=before.fp | extra_fp)


def controls(d):
    base = REC / f"results/R001-{d.name}"
    seq, pre = (np.load(base / (k+".npy")) for k in ("seq", "pre_refine"))
    candidate, phy = d.groups("candidate"), d.groups("phy")
    calls = checked(REC / f"results/R002-{d.name}", "pairs.npy", "pair_keys_sha")
    before = dict(seq=[Outcome(r, groups=seq) for r in d.refs],
                  phy=[Outcome(r, pairs=calls) if r.qfo else Outcome(r, groups=phy) for r in d.refs])
    return pre, seq, candidate, phy, before


def score_additions(d, mode, trial, groups, before, baseline, elapsed, cpu):
    free = np.bincount(baseline)[baseline] == 1
    genes = [g for group in groups for g in group]
    n_pairs = sum(len(g)*(len(g)-1)//2 for g in groups)
    if (len(set(genes)) != len(genes) or not free[genes].all()
            or not all(len(g) == len(set(d.sp[list(g)])) and len(g) > 1 for g in groups)):
        raise ValueError("Not disjoint, single-copy, isolated components")
    for r, original in zip(d.refs, before):
        proposed = append_calls(r, original, groups)
        yield dict(experiment=trial, mode=mode, endpoint=r.name, **proposed.summary,
                   **proposed.change(original), components=len(groups), new_pairs=n_pairs,
                   new_genes=len(genes), group_delta=len(groups)-len(genes),
                   wall_s=elapsed, cpu_s=cpu, process_hwm_kib=resource.getrusage(0).ru_maxrss)


def screen(dataset, dest):
    dest.mkdir(parents=True)
    clock = {}
    with timed(clock, "input"):
        d = Dataset(dataset)
        pre, seq, candidates, phy, before = controls(d)
        q, t, s = [np.load(d.checkpoint/f"hit_{k}.npy", mmap_mode="r") for k in ("queries","targets","scores")]
    with timed(clock, "features"):
        x, y, evidence = prepare(pre, seq, d.sp, q, t, s)
        np.savez(dest / "edges.npz", x=x, y=y, evidence=evidence)
    print(len(x), "mutual eligible pairs", flush=True)
    rows = []
    for m, baseline, free in (("seq", seq, seq), ("phy", phy, candidates)):
        for rule in rules():
            start, cpu = time.monotonic(), time.process_time()
            groups = islands(d.sp, pre, free, x, y, evidence, rule)
            rows.extend(score_additions(d, m, rule.name, groups, before[m], baseline,
                                        time.monotonic()-start, time.process_time()-cpu))
        print(m, [(r["experiment"], r["added_tp"], r["added_fp"]) for r in rows
               if r["mode"] == m and r["endpoint"] == d.refs[0].name], flush=True)
    table(dest / "scores.tsv", rows)
    write(dest / "verified.json", dict(dataset=dataset, job=os.environ["SLURM_JOB_ID"], clock=clock,
        script=digest(__file__), method=digest(os.path.join(os.path.dirname(__file__), "core_repair.py")),
        edges=len(x), files={f.name:digest(f) for f in dest.iterdir()}))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=["ob","three","qfo"])
    p.add_argument("run")
    args = p.parse_args()
    screen(args.dataset, REC / "results" / args.run)
