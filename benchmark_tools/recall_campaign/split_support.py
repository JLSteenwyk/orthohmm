"""R910: partition the eight matched QfO outputs by native pair identity."""
from itertools import product
import os
import sys

import numpy as np

from common import HERE, REC, digest, task_cpus, timed, verify, write
import copy_responses as response
from copy_factorial import CELLS, ENDPOINTS
from endpoint_tables import keyed
from report import table
from validation_register import check, records

LOCK = "9583b92b6145616ed1b0e51dacde82fa754a88af19c2e728b03819508e55b33f"
STAGES = ("base", "full")
ORDER = tuple(product(CELLS, STAGES))
COUNTS = ("tp", "fp", "fn")


def design():
    bits = {(p, s): 1 << i for i, (p, s) in enumerate(ORDER)}
    if (digest(HERE / "SPLIT_AGREEMENT.md") != LOCK or
            records("R909_design") != [dict(policy=p, stage=s, bit=str(b), lock=LOCK)
                                       for (p, s), b in bits.items()]):
        raise ValueError("Changed split design")
    return bits


def combine(parts):
    """Encode set membership, not multiplicity, in a single byte per pair."""
    if len(parts) != 8:
        raise ValueError("Expected eight sorted arrays")
    for v in parts:
        if v.dtype != np.int64 or v.ndim != 1 or np.any(v[1:] <= v[:-1]):
            raise ValueError("Pair keys must be unique sorted int64")
    keys = np.unique(np.concatenate(parts))
    masks = np.zeros(len(keys), dtype=np.uint8)
    for i, part in enumerate(parts):
        masks[np.searchsorted(keys, part)] |= 1 << i
    if not len(keys) or masks.min() == 0:
        raise ValueError("Empty or unassigned union")
    return keys, masks


def inventory(d):
    audit = keyed(records("R816_audit"), "policy", "stage")
    arrays = []
    for policy, stage in ORDER:
        parent, job = response.protocol.CELLS[policy]
        if stage == "base":
            job = parent
            branch = "expanded" if policy == "observed" else policy
            module = response.controls.study.phy if policy == "observed" else response.controls.source
        else:
            branch, module = policy, response.runner
        _, values, receipt = response.read_phy(d, job, branch, module.__file__)
        r = audit[policy, stage]
        if (receipt != r["before" if stage == "base" else "after"] or
                len(values) != int(r["pairs"]) or response.signature(values) != r["sha"]):
            raise ValueError(("Wrong pair file", job))
        arrays.append(values)
    return combine(arrays)


def positions(keys, values):
    at = np.searchsorted(keys, values)
    if np.any(at >= len(keys)) or not np.array_equal(keys[at], values):
        raise ValueError("Expected scored pairs in union")
    return at


def units(ref, keys, masks):
    """Count each scoring row, retaining multiplicity across units."""
    outcome = response.Outcome(ref, pairs=keys)
    true = np.flatnonzero(outcome.tp)
    if ref.name == "VGNC":
        yes = np.zeros(len(true), dtype=np.int64)
        no = np.zeros(len(outcome.fp), dtype=np.int64)
        negatives = np.array([i * ref.n + j for i, j in outcome.fp], dtype=np.int64)
    else:
        extras = np.array(sorted(outcome.fp), dtype=np.int64)
        yes, no = ref.fi[true], ref.fi[extras]
        negatives = ref.keys[extras]
    tp = masks[positions(keys, ref.keys[true])]
    fp = masks[positions(keys, negatives)]
    size = len(outcome.counts)
    # Index 0 holds reference positives absent from every cell, not true negatives.
    by = np.zeros((256, size, 2), np.int64)
    np.add.at(by[:, :, 0], (tp, yes), 1)
    np.add.at(by[:, :, 1], (fp, no), 1)
    by[0, :, 0] = outcome.counts[:, 2]
    if not np.array_equal(by[1:].sum(axis=0), outcome.counts[:, :2]):
        raise ValueError("Counts changed in partition")
    return by


def validate(by, bits, ref):
    scores = keyed(records("R816_scores", endpoint=ref.name), "policy", "stage")
    moves = keyed(records("R816_changes", endpoint=ref.name), "policy", "prior", "stage")
    swiss = keyed(records("R816_units"), "policy", "stage", "unit")
    all_true = by[:, :, 0].sum(axis=0)
    for (policy, stage), bit in bits.items():
        active = (np.arange(256) & bit) != 0
        rows = by[active].sum(axis=0)
        counts = np.column_stack([rows, all_true - rows[:, 0]])
        for name, value in zip(COUNTS, counts.sum(axis=0)):
            check(scores[policy, stage][name], value, name)
        if ref.name == "SwissTrees":
            for j, row in enumerate(counts):
                for name, value in zip(COUNTS, row):
                    check(swiss[policy, stage, str(j)][name], value, name)
        prior = {"observed_" + stage: bits["observed", stage]}
        if stage == "full":
            prior["base"] = bits[policy, "base"]
        for key, old in prior.items():
            previous = (np.arange(256) & old) != 0
            r = moves[policy, key, stage]
            for select, fields in [(previous & active, ("retained_tp", "retained_fp")),
                                   (~previous & active, ("added_tp", "added_fp")),
                                   (previous & ~active, ("lost_tp", "removed_fp"))]:
                for name, value in zip(fields, by[select].sum(axis=(0, 1))):
                    check(r[name], value, name)


def emit(d, keys, masks, bits):
    order = np.argsort(masks, kind="stable")
    counts = np.bincount(masks, minlength=256)
    boundaries = np.cumsum(counts)
    codes = np.flatnonzero(counts)
    summary, data = [], []
    for code in codes:
        ii = order[boundaries[code - 1]:boundaries[code]]
        summary.append(dict(mask=int(code), pairs=int(counts[code]), sha=response.signature(keys[ii])))
    for key, bit in bits.items():
        selected = keys[(masks & bit) != 0]
        r, = records("R816_audit", policy=key[0], stage=key[1])
        if response.signature(selected) != r["sha"]:
            raise ValueError(("Partition failed to reconstruct cell", key))
    if tuple(r.name for r in d.refs) != ENDPOINTS:
        raise ValueError("Different endpoints")
    for ref in d.refs:
        by = units(ref, keys, masks)
        validate(by, bits, ref)
        for code in [0, *codes]:
            for j, (t, f) in enumerate(by[code]):
                data.append(dict(mask=int(code), endpoint=ref.name, unit=j, tp=int(t), fp=int(f)))
    return summary, data


def run(name):
    bits = design()
    if task_cpus() != 1:
        raise ValueError("Expected a single core")
    pins = verify()
    dest = REC / "results" / name
    dest.mkdir()
    inputs = ("R909_design", "R816_audit", "R816_changes", "R816_scores", "R816_units", "R817_effects")
    files = {k: digest(HERE / (k + ".tsv")) for k in inputs}
    if {r["context"] for r in records("R817_effects", scope="within")} != set(CELLS):
        raise ValueError("Incomplete paired experiment")
    clock = {}
    with timed(clock, "union"):
        d = response.dataset("qfo")
        keys, masks = inventory(d)
    with timed(clock, "support"):
        census, results = emit(d, keys, masks, bits)
        for key, value in files.items():
            if digest(HERE / (key + ".tsv")) != value:
                raise ValueError("Evidence changed")
        table(dest / "masks.tsv", census)
        table(dest / "units.tsv", results)
    write(dest / "verified.json", dict(job=os.environ["SLURM_JOB_ID"], dataset="qfo", script=digest(__file__),
          pins=pins, clock=clock, protocol=LOCK, inputs=files, reader=digest(response.read_phy.__code__.co_filename),
          files={p.name: digest(p) for p in dest.glob("*.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1])
