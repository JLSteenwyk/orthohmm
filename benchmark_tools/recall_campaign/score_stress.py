"""R900. Where does one unit of supplementary HMM score matter? Not inference."""
from itertools import product
import os
import shutil
import sys

import numpy as np

import recovery_factorial as model
import second_opportunities as design
from common import HERE, REC, digest, task_cpus, timed, write
from reference import contains
from report import table
from second_margin import margins
from validation_register import records


def gate_values(raw, query, database):
    gap = (np.log(.134) + np.log(query.astype(float)) + np.log(database.astype(float))
           - np.log(1e-4) - .3176 * raw)
    if not np.isfinite(gap).all() or any(np.any(np.abs(gap - .3176 * x) <= 1e-10)
                                        for x in (-1, 0, 1)):
        raise ValueError("Indeterminate HMM gate")
    return np.where(gap < -.3176, -1, np.where(gap < 0, 0, np.where(gap < .3176, 1, 2)))


def material(d, seq, lengths, primary):
    pilot, _, prior = design.verified("R053", d.name)
    folder, _, source = design.verified("R832", d.name)
    with np.load(folder/"matrix.npz") as f:
        genes, choice, accepted = f["genes"], f["choice"], f["accepted"]
    reps, masks = design.families.representatives(seq, d.sp, lengths)
    if not np.array_equal(genes, reps):
        raise ValueError("Different queries")
    store, ids, taxa = design.database(d, seq, lengths)
    size = np.empty(d.n, np.int64)
    size[ids] = np.repeat([len(s.flat_sequences) for s in store.species.values()],
                          [s.num_sequences for s in store.species.values()])
    left, parts, checks = 0, [], []
    for i, batch in enumerate(design.scored(d, store, genes, masks)):
        pending, values, normalized = batch
        these = taxa[left:left+pending.shape[1]]
        local, yes, _, _ = design.decode(batch, ids, genes, these, masks, d.sp)
        if not (np.array_equal(choice[:, these], local) and np.array_equal(accepted[:, these], yes)):
            raise ValueError("Nomination drift")
        r, c = np.nonzero(local >= 0)
        q, t = genes[r], local[r, c]
        denominator = np.sqrt(lengths[q].astype(float) * lengths[t])
        raw = np.rint(normalized * denominator).astype(np.int32)
        check = margins(raw, lengths[q], size[t], values, lengths[t], normalized)
        if d.name == "qfo":
            a, = records("R838_margins", dataset="qfo", block=str(i))
            ref = np.load(REC/"results/R809-native"/f"block-{i}-raw.npy", mmap_mode="r")
            if not np.array_equal(raw, ref) or any(float(a[k]) != v for k, v in check.items()):
                raise ValueError("Not the R838 population")
        cuts = gate_values(raw, lengths[q], size[t])
        if (not np.array_equal(cuts <= 0, yes[r, c]) or check["pass_by_one"] != int((cuts == 0).sum())
                or check["miss_by_one"] != int((cuts == 1).sum())):
            raise ValueError("Wrong point conversion")
        checks.append(dict(block=i, **check))
        eligible = cuts <= 1
        parts.append(tuple(x[eligible] for x in (q, t, raw, denominator, cuts)))
        left += len(these)
    if left != len(taxa):
        raise ValueError("Incomplete schedule")
    q, t, raw, scale, cutoff = (np.concatenate(p) for p in zip(*parts, strict=True))
    first = design.index(*primary[:2], d.n)
    first.sort()
    full = design.index(q, t, d.n)
    if len(np.unique(full)) != len(full):
        raise ValueError("Repeated secondary proposal")
    common = contains(first, full)
    selected = cutoff <= 0
    with np.load(pilot/"novel.npz") as base:
        novel = design.verify_subset(d.n, first, (q[selected], t[selected], raw[selected]/scale[selected]),
                                     tuple(base[k] for k in ("x", "y", "score")))
    counts, = records("R832_design", dataset=d.name)
    if (len(novel) != int(counts["novel"]) or sum(x["tested"] for x in checks) != int(counts["tested"])
            or int(selected.sum()) != int(counts["hits"])):
        raise ValueError("Wrong aggregate inventory")
    return (q, t, raw, scale, cutoff, common), checks, prior, source


def perturb(data, gate, shift):
    q, t, raw, scale, cutoff, common = data
    if shift not in (-1, 0, 1) or gate not in (-1, 0, 1):
        raise ValueError("Unregistered stress")
    # Repeated primary scores are fixed. Never turn off the repeated-hit check.
    use = cutoff <= gate
    new = ~common[use]
    values = (raw[use] + shift * new) / scale[use]
    return (q[use], t[use], values), dict(gate=gate, shift=shift, passed=len(values),
                                          common=int((~new).sum()), novel=int(new.sum()))


def projection(d, setup, lengths, rooted, leaders, mode):
    pre, seq, can, phy, _ = setup
    tree = mode == "phy"
    plan = model.rec.RecoveryPlan.prepare(d.sp, pre, can if tree else seq, lengths, leaders,
                                          phylogenetic=tree)
    groups, island = plan.recover(phy if tree else seq)
    if tree:
        active = np.flatnonzero(np.bincount(phy)[phy] != np.bincount(groups)[groups])
        added = model.extra_pairs(d.n, phy, groups, d.sp, active)
        keys = np.sort(np.r_[rooted, added])
        if np.any(np.diff(keys) <= 0) or np.any(groups[keys // d.n] != groups[keys % d.n]):
            raise ValueError("Invalid pair")
    else:
        groups = model.reciprocal_cores.separate_cores(groups, d.sp, leaders)
        keys = np.empty(0, np.int64)
    return groups, keys, dict(links=len(plan.links.left), copies=len(plan.copies[0]),
                              isolated=int(island.sum()))


def shared_counts(first, second, sp):
    if len(first) != len(second) or len(first) != len(sp) or not len(first):
        raise ValueError("Incompatible partitions")
    k = first.astype(np.int64) * (int(second.max()) + 1) + second
    _, labels = np.unique(k, return_inverse=True)
    return model.group_stats(labels, sp)


def compare(d, key, groups, pairs, anchor, stage):
    mode = key["mode"]
    baseline, original = anchor["groups"], anchor["keys"]
    zero = key["shift"] == key["gate"] == 0
    stats = model.group_stats(groups, d.sp)
    old = model.group_stats(baseline, d.sp)
    shared = shared_counts(baseline, groups, d.sp)
    if zero and (not np.array_equal(groups, baseline) or not np.array_equal(pairs, original)):
        raise ValueError("Not the R135 assignment")
    if mode == "phy":
        common = int(contains(original, pairs).sum())
        n, before = len(pairs), len(original)
    else:
        common = shared["cross_pairs"]
        n, before = stats["cross_pairs"], old["cross_pairs"]
    summary = dict(**key, **stage, groups=stats["groups"], singletons=stats["singletons"],
                   members_added=stats["all_pairs"] - shared["all_pairs"],
                   members_lost=old["all_pairs"] - shared["all_pairs"],
                   cross=n, cross_added=n-common, cross_lost=before-common,
                   partition=model.signature(groups),
                   native=model.signature(pairs) if mode == "phy" else "NA")
    for ref in d.refs:
        native = ref.qfo and mode == "phy"
        first = model.Outcome(ref, pairs=original) if native else model.Outcome(ref, groups=baseline)
        now = model.Outcome(ref, pairs=pairs) if native else model.Outcome(ref, groups=groups)
        r, = records("R530_scores", mode=mode, mask="15", endpoint=ref.name)
        if (r["groups_hash"] != model.signature(baseline)
                or (mode == "phy" and model.signature(original) != r["pair_hash"])
                or any(float(r[k]) != first.summary[k] for k in ("tp", "fp", "fn", "precision", "recall", "f1"))
                or int(r["native"]) != before):
            raise ValueError("Changed R530 anchor")
        yield dict(**summary, endpoint=ref.name, **now.summary, **now.change(first))


def run(label):
    ds = label.split("-")[1]
    if task_cpus() != 1 or shutil.disk_usage(REC).free < 220 * 2**30:
        raise ValueError("Resources")
    model.validate()
    dest = REC/"results"/label
    dest.mkdir()
    clock = {}
    with timed(clock, "material"):
        d = design.Dataset(ds)
        setup = model.controls(d)
        lengths = np.load(design.artifact("R003", ds, "trace.npz"))["lengths"].astype(np.int32)
        primary = model.get_hits(d)
        inputs, checks, prior, source = material(d, setup[1], lengths, primary)
        anchor = {mode: model.cache(d, "R135", mode) for mode in ("seq", "phy")}
        rooted = model.root(d, setup[2], setup[3], "equal")
        table(dest/"checks.tsv", checks)
    outcomes = []
    for gate, shift in product((0, -1, 1), repeat=2):
        print("stress", ds, gate, shift, flush=True)
        with timed(clock, f"cell_{gate}_{shift}"):
            extra, key = perturb(inputs, gate, shift)
            h = model.rec.evidence.leaders(d.sp, primary, extra)
            for mode in ("seq", "phy"):
                groups, pairs, stage = projection(d, setup, lengths, rooted, h, mode)
                outcomes.extend(compare(d, dict(**key, mode=mode), groups, pairs, anchor[mode], stage))
            del h
    table(dest/"scores.tsv", outcomes)
    model.validate()
    write(dest/"verified.json", dict(dataset=ds, job=os.environ["SLURM_JOB_ID"], clock=clock, prior=prior,
          source=source, code=digest(__file__), design=digest(HERE/"SCORE_STRESS.md"),
          files={p.name: digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    run(sys.argv[1])
