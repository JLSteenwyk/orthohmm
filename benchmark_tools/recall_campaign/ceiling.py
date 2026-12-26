"""Post-freeze reachability bounds, never inference rules or estimated performance."""
import argparse
import os

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

# Load the selected application before importing the historical scoring adapters.
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import family_recovery as rec

from candidate import root
from common import REC, digest, read, timed, write
from reference import Dataset
from report import table
from scores import Outcome
from screen_bridge import get_hits
from screen_combine import cache
from screen_islands import controls
from screen_sparse import read_extra


def connectivity(plan, groups, intact, sizes, rich, filtered):
    """Allow any path, ignoring conflicts along it, union order and copy-risk vetoes."""
    edges = plan.links
    x, y = edges.left, edges.right
    u, v = groups[x], groups[y]
    keep = intact[x] & intact[y]
    a, b, rows = plan.copies
    if filtered:
        left, right = plan.lengths[x], plan.lengths[y]
        ratio = .75 if plan.phylogenetic else .5
        keep &= (edges.gap >= .15) & (np.minimum(left, right) >= ratio*np.maximum(left, right))
        if plan.phylogenetic:
            use = (rows[:, 0] >= 1.) & (rows[:, 1] >= .05) & (rows[:, 2] >= 0.)
            a, b = a[use], b[use]
        else:
            keep &= edges.copy_margin >= 0.
            keep &= sizes[u]+sizes[v] <= 3*(rich[u]+rich[v])
    src, dst = np.r_[u[keep], groups[a]], np.r_[v[keep], groups[b]]
    matrix = coo_matrix((np.ones(len(src), bool), (src, dst)), shape=(len(sizes),)*2)
    return connected_components(matrix, directed=False)[1]


def admissible(x, y, g, intact, sizes, masks, isolated, pre):
    """Necessary pairwise conditions, even if every missing HMM link were supplied."""
    u, v = g[x], g[y]
    normal = ~isolated[x] & ~isolated[y] & (sizes[u]+sizes[v] <= 200)
    copies = isolated[x] & isolated[y] & (pre[x] == pre[y])
    return ((u != v) & intact[x] & intact[y] & (normal | copies)
            & ~np.any(masks[u] & masks[v], axis=1))


def split_possible(labels, sizes, rich, width):
    # Overlap in >=10 species needs at least ten non-first copies. Complementary
    # mergers cannot create repeated taxa. Counting all reachable copies is generous.
    if width < 10:
        return np.zeros(len(sizes), bool)
    if labels is None:
        return np.ones(len(sizes), bool)
    spare = np.bincount(labels, weights=sizes-rich)
    return spare[labels] >= 10


def forced_seq(ref, old_fp, g, split):
    def gene(index):
        if ref.macro:
            return ref.x[index]
        return index[-2]
    return {k for k in old_fp if not split[g[gene(k)]]}


def bound(ref, old, actual, second, g, reachable, split, mode, scope):
    # A row-wise oracle: permit separately beneficial rooting choices even
    # within a single tree, never charge an error for a new bridge.
    within = old.tp | second.tp
    floor = old.fp & second.fp if mode == "phy" else forced_seq(ref, old.fp, g, split)
    possible = within | (ref.positive & ref.eligible & reachable)
    result = Outcome(ref, pred=possible, fp=floor)
    if np.any(actual.tp & ~possible) or not floor <= actual.fp:
        raise ValueError(("Not a valid bound on the frozen treatment", mode, ref.name, scope))
    if any(have > best + 1e-13 for have, best in zip(actual.score, result.score)):
        raise ValueError("Optimistic result lower than verified calls")
    return dict(mode=mode, endpoint=ref.name, scope=scope, actual_f1=actual.score[-1],
                actual_fn=actual.summary["fn"], actual_fp=len(actual.fp),
                root_only_tp_left=int((within & ~actual.tp).sum()),
                bridge_tp_left=int((possible & ~within & ~actual.tp).sum()),
                unreachable_tp=result.summary["fn"], unavoidable_fp=len(floor),
                upper_precision=result.score[0], upper_recall=result.score[1],
                upper_f1=result.score[2], room_f1=result.score[2]-actual.score[2])


def assess(d, mode, leaders, lengths, control):
    pre, seq, can, phy, before = control
    is_phy = mode == "phy"
    g, basis = (phy, can) if is_phy else (seq, seq)
    outputs = cache(d, "R135", mode)
    alternative = root(d, can, phy, "equal") if is_phy and any(r.qfo for r in d.refs) else None
    plan = rec.RecoveryPlan.prepare(d.sp, pre, basis, lengths, leaders, phylogenetic=is_phy)
    sizes, rich, masks = rec.composition(g, d.sp)
    bsize = np.bincount(basis)[basis]
    intact = sizes[g] == bsize
    isolated = (bsize == 1) & (np.bincount(pre)[pre] > 1)
    limits = {"filtered": connectivity(plan, g, intact, sizes, rich, True),
              "all_proposals": connectivity(plan, g, intact, sizes, rich, False),
              "no_link_limit": None}
    for r, old in zip(d.refs, before[mode]):
        if is_phy and r.qfo:
            actual = Outcome(r, pairs=outputs["keys"])
            second = Outcome(r, pairs=alternative)
        else:
            actual = Outcome(r, groups=outputs["groups"])
            second = old
        ok = np.zeros(len(r.x), bool)
        ok[r.eligible] = admissible(r.x[r.eligible], r.y[r.eligible], g, intact,
                                     sizes, masks, isolated, pre)
        last = actual.score[-1]
        for name, labels in limits.items():
            possible = ok if labels is None else ok & (labels[g[r.x]] == labels[g[r.y]])
            split = split_possible(labels, sizes, rich, int(d.sp.max())+1) if not is_phy else None
            record = bound(r, old, actual, second, g, possible, split, mode, name)
            if record["upper_f1"] + 1e-13 < last:
                raise ValueError("Non-nested bound")
            last = record["upper_f1"]
            yield record


def run(dataset, dest):
    dest.mkdir(parents=True)
    clock = {}
    with timed(clock, "load"):
        d = Dataset(dataset)
        control = controls(d)
        trace = REC/f"results/R003-{d.name}/trace.npz"
        if digest(trace) != read(trace.parent/"verified.json")["trace"]:
            raise ValueError("Trace changed")
        lengths = np.load(trace)["lengths"]
        extra = read_extra(d, "R053")
        leaders = rec.evidence.leaders(d.sp, get_hits(d), tuple(extra[k] for k in ("x", "y", "score")))
    rows = []
    for mode in ("seq", "phy"):
        with timed(clock, mode):
            rows.extend(assess(d, mode, leaders, lengths, control))
    table(dest/"bounds.tsv", rows)
    write(dest/"verified.json", dict(dataset=d.name, clock=clock, job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__), recovery=digest(rec.__file__), files={"bounds.tsv":digest(dest/"bounds.tsv")}))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args = p.parse_args()
    run(args.dataset, REC/f"results/{args.run}")
