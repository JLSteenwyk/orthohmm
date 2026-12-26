"""R543: new multi-copy tree contexts from the HMM-only graph, before seeing labels."""
import os
import sys

import numpy as np

from teacher_data import Input, validate
from common import REC, digest, read, write, timed
from flow_capacity import ceiling
import global_capacity as gc
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache


class ContextInput(Input):
    def groups(self, key):
        if key != "candidate":
            raise KeyError(key)
        return self.can


def equal_blocks(a, b):
    return gc.stable(a, b) & gc.stable(b, a)


def distinct(blocks, labels, mask, size):
    key = blocks[mask].astype(np.int64)*len(labels) + labels[mask]
    return np.bincount(np.unique(key)//len(labels), minlength=size)


def strata(blocks, old, sp, pre, can, lengths, bins=24):
    n = len(blocks)
    if (not n or any(len(a) != n or np.any(a < 0) or np.max(a) >= n
           for a in (old, sp, pre, can, blocks)) or len(lengths) != n or np.any(lengths <= 0)):
        raise ValueError("Incorrect roster")
    size = np.bincount(blocks)
    m = len(size)
    if np.any(size == 0) or not bins > 0:
        raise ValueError("Require dense labels and positive bin count")
    intact = gc.stable(blocks, old)
    support = distinct(blocks, old, intact, m)
    species = distinct(blocks, sp, intact, m)
    taxa = distinct(blocks, sp, np.ones(n, bool), m)
    identical = equal_blocks(blocks, pre) | equal_blocks(blocks, can)
    eligible = ((size > taxa) & (support >= 2) & (species >= 2) &
                (np.bincount(blocks[identical], minlength=m) == 0))
    regime = np.where(size <= 200, 1, np.where(size <= 1000, 2, 3))*eligible
    work = size*np.bincount(blocks, weights=lengths, minlength=m).astype(np.int64)
    pilot = np.zeros(m, bool)
    weights = np.zeros(m, np.int32)
    for i in (1, 2):
        subset = np.flatnonzero(regime == i)
        order = subset[np.argsort(work[subset], kind="stable")]
        for section in np.array_split(order, bins):
            if section.size:
                idx = section[len(section)//2]
                pilot[idx] = True
                weights[idx] = len(section)
        if weights[subset].sum() != len(order):
            raise ValueError("Missing size stratum")
    return dict(size=size, taxa=taxa, intact=intact, intact_species=species,
                intact_roots=support, work=work, pilot=pilot, weights=weights, regime=regime)


def nominate(d):
    groups, pins = gc.inputs(d)
    label_file = REC/f"results/R135-{d.name}/phy.npz"
    trace = REC/f"results/R003-{d.name}/trace.npz"
    if digest(trace) != read(trace.parent/"verified.json")["trace"]:
        raise ValueError("Missing lengths")
    old = cache(d, "R135", "phy")
    lengths = np.load(trace)["lengths"]
    if not np.array_equal(groups["pre_refine"], d.pre):
        raise ValueError("Unverified original partition")
    parts = strata(groups["conditional"], old["groups"], d.sp, d.pre, d.can, lengths)
    return dict(parts, block=groups["conditional"], raw=groups["native"]), old, dict(
        **pins, phy=digest(label_file), lengths=digest(trace), code=digest(__file__),
        input=digest(gc.__file__))


def opportunity(ref, prior, old, context):
    x, y = ref.x, ref.y
    b, intact, raw = (context[k] for k in ("block", "intact", "raw"))
    eligible = (b[x] == b[y]) & (old[x] != old[y]) & intact[x] & intact[y]
    for name, codes in [("small", [1]), ("large", [2]), ("combined", [1, 2]), ("above", [3])]:
        available = np.isin(context["regime"], codes)
        for agree in (False, True):
            scope = eligible & available[b[x]]
            if agree:
                scope &= raw[x] == raw[y]
            gained = ref.eligible & ref.positive & ~prior.pred & scope
            yield dict(endpoint=ref.name, stratum=name, raw_support=agree, contexts=int(available.sum()),
                       involved=int(np.unique(b[x[gained]]).size),
                       **ceiling(ref, prior, scope))


def run(ds, dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock, "nominate"):
        d = ContextInput(ds)
        context, old, stamp = nominate(d)
        np.savez_compressed(dest/"roster.npz", **context)
        totals = []
        for i, label in enumerate(("excluded", "small", "large", "above")):
            flag = context["regime"] == i
            rec = dict(stratum=label, groups=int(flag.sum()), genes=int(context["size"][flag].sum()),
                       pilot=int(context["pilot"][flag].sum()), work=int(context["work"][flag].sum()))
            print(rec, flush=True)
            totals.append(rec)
        table(dest/"census.tsv", totals)
    with timed(clock, "assess"):
        dsref = Dataset(ds)
        if dsref.ids != d.ids or not np.array_equal(dsref.sp, d.sp):
            raise ValueError("Proteome mismatch")
        items = []
        for r in dsref.refs:
            before = Outcome(r,pairs=old["keys"]) if r.qfo else Outcome(r,groups=old["groups"])
            items.extend(opportunity(r, before, old["groups"], context))
        table(dest/"bounds.tsv", items)
    write(dest/"verified.json", dict(dataset=ds, job=os.environ["SLURM_JOB_ID"],
          clock=clock, inputs=stamp, files={f.name:digest(f) for f in dest.iterdir()}))


if __name__ == "__main__":
    run(sys.argv[1], REC/"results"/sys.argv[2])
