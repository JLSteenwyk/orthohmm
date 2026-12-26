"""Fixed predictions, changing evaluation subsets. No refitting or holdout claims."""
import argparse
import copy
import os

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from common import HERE, REC, digest, read, write, timed
from panel import rows
from reference import Dataset
from report import table
from scores import Outcome, flatten
from screen_combine import cache
from screen_islands import controls
from stages import checked
from strata import distances, swiss_masks

PARTITION = HERE.parent/"results/orthobench_phylogeny_partition_20260902.json"
PARTITION_SHA = "71ce14f0c0df944cb40028a2f63b667875b28e2ac8397831d15c56a421e5826d"
METRICS = ("precision", "recall", "f1")


def ends(r, keys):
    if r.macro:
        return r.x[keys], r.y[keys]
    if not keys:
        return (np.empty(0, int),)*2
    return np.asarray([k[-2:] for k in keys], int).T


def scores(before, after):
    return {k+field: float(value) for u, field in enumerate(METRICS) for k, value in
            (("control_", before[u]), ("selected_", after[u]), ("d_", after[u]-before[u]))}


def withhold(r, outcome, species):
    # Original opportunities are fixed: remove incident rows, not the genes
    # from production, and do not change weights, exclusions or VGNC aliases.
    keep = (r.sp[r.x] != species) & (r.sp[r.y] != species)
    keys = sorted(outcome.fp)
    x, y = ends(r, keys)
    negatives = {k for k, use in zip(keys, (r.sp[x] != species) & (r.sp[y] != species)) if use}
    counts = outcome.components(keep & outcome.tp, negatives, keep & r.positive & ~outcome.tp)
    return flatten(r, counts)


def blocks(r):
    if r.name == "OrthoBench":
        if digest(PARTITION) != PARTITION_SHA:
            raise ValueError("Changed historical split")
        design = read(PARTITION)
        used = np.zeros(len(r.families), int)
        for label in ("development", "validation"):
            selected = np.isin(r.families, design[label])
            if selected.sum() != len(design[label]):
                raise ValueError("Missing RefOG")
            used += selected
            yield "old_"+label, selected
        if not np.all(used == 1):
            raise ValueError("Overlapping or incomplete split")


def block_score(outcome, select):
    r = copy.copy(outcome.ref)
    if r.name == "OrthoBench":
        r.groups = {k:r.groups[i] for k, i in enumerate(np.flatnonzero(select))}
    return flatten(r, outcome.counts[select])


def strata(r, mode, before, after, distance, trace, d, ev):
    x, y = r.x, r.y
    if not r.present.all() or not np.array_equal(x, ev["x"]) or not np.array_equal(y, ev["y"]):
        raise ValueError("Changed reference")
    lx, ly = trace["lengths"][x], trace["lengths"][y]
    small, large = np.minimum(lx, ly), np.maximum(lx, ly)
    dist = distance[r.sp[x], r.sp[y]]
    between = dist > 0
    close, far = np.quantile(dist[r.positive & between], [1/3, 2/3])
    selections = {"all":r.positive, "within_species":r.sp[x] == r.sp[y],
             "near":between & (dist < close), "middle":(dist >= close) & (dist < far),
             "far":dist >= far, "short_min_lt150":small < 150, "long_max_ge1000":large >= 1000,
             "length_ratio_lt0.5":small < .5*large, "entropy_min_lt3.5":np.minimum(
                 trace["entropy"][x], trace["entropy"][y]) < 3.5,
             "no_selected_pair":~ev["selected"], "indirect":~ev["significant"],
             "refinement_loss":ev["pre_refine"] & ~ev["seq"]}
    if r.name == "SwissTrees":
        selections.update(swiss_masks(d, r))
    counts = {row["stratum"]:int(row["n"]) for row in rows(HERE/"TRACE_strata.tsv")
              if row["endpoint"] == r.name}
    for label, mask in selections.items():
        sel = mask & r.positive
        n = int(sel.sum())
        if label != "no_selected_pair" and n != counts.get(label, 0):
            raise ValueError(("Baseline stratum changed", label))
        if not n:
            continue
        start, end = before.tp[sel], after.tp[sel]
        yield dict(endpoint=r.name, mode=mode, stratum=label, positives=n,
                   control_tp=int(start.sum()), selected_tp=int(end.sum()),
                   recovered=int((end & ~start).sum()), lost=int((start & ~end).sum()),
                   raw_control_recall=start.mean(), raw_selected_recall=end.mean(),
                   d_raw_recall=end.mean()-start.mean(), q33=close, q67=far)


def vgnc_units(r, old, new):
    """Connect overlapping labels AND cross-label errors in either arm."""
    n = len(r.families)
    fp = sorted(old.fp | new.fp)
    x, y = ends(r, fp)
    u, v = np.r_[r.fi, r.fi, x+n], np.r_[r.x+n, r.y+n, y+n]
    matrix = coo_matrix((np.ones(len(u), bool), (u, v)), shape=(n+r.n,)*2)
    ids = connected_components(matrix, directed=False)[1]
    if not np.array_equal(ids[r.fi], ids[n+r.x]) or not np.array_equal(ids[n+x], ids[n+y]):
        raise ValueError("Dependency not captured")
    _, comp = np.unique(ids[:n], return_inverse=True)
    group = comp[r.fi]
    def counts(outcome):
        exact = np.bincount(group[outcome.tp], minlength=comp.max()+1)
        labels = np.searchsorted(np.unique(ids[:n]), ids[n+ends(r, sorted(outcome.fp))[0]])
        err = np.bincount(labels, minlength=len(exact))
        return np.stack([exact, err, np.bincount(group)-exact], axis=1)
    return np.bincount(comp), counts(old), counts(new)


def dependency(r, mode, old, new):
    widths, a, b = vgnc_units(r, old, new)
    if not np.array_equal(a.sum(axis=0), old.counts[0]) or not np.array_equal(b.sum(axis=0), new.counts[0]):
        raise ValueError("VGNC unit sums")
    def leave_out(data):
        t, f, m = (data.sum(axis=0)-data).T
        if min(t+f) == 0 or min(t+m) == 0:
            raise ValueError("Cannot compute deletion sensitivity")
        p, recall = t/(t+f), t/(t+m)
        return np.stack([p, recall, 2*p*recall/(p+recall)], axis=1)
    delta = leave_out(b)-leave_out(a)
    for i, metric in enumerate(METRICS):
        yield dict(endpoint=r.name, mode=mode, metric=metric, labels=widths.sum(),
                   components=len(a), max_labels=widths.max(), max_positives=(b[:,0]+b[:,2]).max(),
                   changed_units=int(np.any(a != b, axis=1).sum()),
                   d_full=new.score[i]-old.score[i], min_drop_one=delta[:,i].min(),
                   max_drop_one=delta[:,i].max(), negative_drop_one=int((delta[:,i] < 0).sum()))


def run(name, dest):
    dest.mkdir(parents=True)
    clock = {}
    with timed(clock, "load"):
        d = Dataset(name)
        initial = controls(d)[-1]
        distance = distances(d)
        trace = checked(REC/f"results/R003-{name}", "trace.npz", "trace")
    contrast, sensitivity, dependencies = [], [], []
    for mode in ("seq", "phy"):
        with timed(clock, mode):
            candidate = cache(d, "R135", mode)
            for r, old in zip(d.refs, initial[mode]):
                new = (Outcome(r, pairs=candidate["keys"]) if mode == "phy" and r.qfo else
                       Outcome(r, groups=candidate["groups"]))
                wanted, = (row for row in rows(HERE/"R135_scores.tsv")
                           if row["mode"] == mode and row["endpoint"] == r.name)
                if any(float(wanted[k]) != new.summary[k] for k in METRICS):
                    raise ValueError("Changed predictions")
                observation = cache(d, "R005", r.name)
                contrast.extend(strata(r, mode, old, new, distance, trace, d, observation))
                for sp in np.unique(d.sp):
                    if not np.any((d.sp[r.x] == sp) | (d.sp[r.y] == sp)) and r.name != "OrthoBench":
                        continue
                    sensitivity.append(dict(endpoint=r.name, mode=mode, subset="drop_taxon", index=sp,
                        **scores(withhold(r, old, sp), withhold(r, new, sp))))
                splits = list(blocks(r))
                if r.name == "SwissTrees":
                    mask = swiss_masks(d, r)["upper_dup"]
                    high = np.bincount(r.fi[mask], minlength=len(r.families)) > 0
                    splits = [("upper_dup", high), ("lower_dup", ~high)]
                for label, use in splits:
                    sensitivity.append(dict(endpoint=r.name, mode=mode, subset=label, index="NA",
                        families=int(use.sum()), **scores(block_score(old, use), block_score(new, use))))
                if r.name == "VGNC":
                    dependencies.extend(dependency(r, mode, old, new))
    table(dest/"strata.tsv", contrast)
    table(dest/"sensitivity.tsv", sensitivity)
    if dependencies:
        table(dest/"dependency.tsv", dependencies)
    write(dest/"verified.json", dict(dataset=d.name, clock=clock, job=os.environ["SLURM_JOB_ID"],
        code=digest(__file__), files={p.name:digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args = p.parse_args()
    run(args.dataset, REC/f"results/{args.run}")
