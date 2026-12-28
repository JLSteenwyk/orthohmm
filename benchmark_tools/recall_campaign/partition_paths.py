"""R992. Intersect saved QfO histories, candidate memberships and native pair sets."""
from collections import Counter
import os
import shutil
import sys

import numpy as np

from bridge_read import validate_build
from common import HERE, REC, WORKING, digest, labels, read_groups, task_cpus, timed, write
import copy_demand as demand
import copy_observations as observed
from family_exchange import fingerprint
from panel import rows
from recall_origins import cache, original
from report import table
import split_support as support
from validation_register import records


LOCK = "44bccc1b3684f4adecf82ae7a4a633b1ab1a4ea57238968c0924bb27ebbea4e3"
STAGES = ("refined", "candidates")
SERIES = ("raw", "slots", "vacant")


def partitions(d):
    root = demand.checked("R789")
    groups = {r.name: {s: np.zeros(len(r.keys), dtype=np.uint8) for s in STAGES} for r in d.refs}
    entries = list(rows(root/"layers.tsv"))
    if len(entries) != 8 or {(r["stage"], r["policy"]) for r in entries} != {
            (s, p) for s in STAGES for p in observed.OPTIONS}:
        raise ValueError("Incomplete partitions")
    for entry in entries:
        policy, stage = entry["policy"], entry["stage"]
        part = root/policy
        target = part/"refined.txt" if stage == "refined" else part/WORKING/observed.branch.SUPER
        if digest(target) != entry["partition"]:
            raise ValueError("Different groups")
        y = labels(read_groups(target, d.ids), d.n)
        bit = 1 << tuple(observed.OPTIONS).index(policy)
        for r in d.refs:
            groups[r.name][stage] |= r.prediction(groups=y).astype(np.uint8)*bit
    return groups


def proposals(d):
    result = {r.name: np.zeros(len(r.keys), dtype=np.uint8) for r in d.refs}
    previous = None
    with np.load(demand.checked("R938")/"sets.npz", allow_pickle=False) as stored:
        for j, rule in enumerate(SERIES):
            values = stored[rule]
            check, = records("R938_audit", rule=rule)
            if (values.ndim != 1 or len(values) != int(check["added"])
                    or fingerprint(values) != check["additions"] or np.any(np.diff(values) <= 0)
                    or previous is not None and not np.isin(values, previous, assume_unique=True).all()):
                raise ValueError("Unexpected proposal input")
            for r in d.refs:
                result[r.name] |= r.prediction(pairs=values).astype(np.uint8) << j
            previous = values
    return result


def codes(keys, masks, ref):
    # A relationship absent from every native result still contributes to recall.
    if not len(keys) or masks.shape != keys.shape:
        raise ValueError("Incomplete union")
    at = np.minimum(np.searchsorted(keys, ref.keys), len(keys)-1)
    return np.where(ref.eligible & (keys[at] == ref.keys), masks[at], 0)


def describe(ref, evidence, states, groups, native, donors):
    before, after, peer = states
    if (not np.array_equal(evidence["final"], before.pred)
            or any(not np.array_equal(evidence[k], getattr(ref, k)) for k in ("x", "y", "fi", "positive"))
            or not np.array_equal((native & 1) != 0, before.pred)
            or not np.array_equal((native & 2) != 0, after.pred)
            or np.any(after.pred & (donors != 0))):
        raise ValueError("Different control, recovery or offer")
    unit = np.zeros_like(ref.fi) if ref.name == "VGNC" else ref.fi
    names = ("unit", "of", *STAGES, "native", "donor")
    columns = (unit, peer.pred, *(groups[s] for s in STAGES), native, donors)
    seen = np.zeros_like(ref.positive)
    for reason, mask in [("control_hit", before.tp), *original(evidence, ref)]:
        if (seen & mask).any():
            raise ValueError("Nonexclusive reasons")
        seen |= mask
        entries = Counter(zip(*(v[mask].astype(int).tolist() for v in columns), strict=True))
        for key, n in sorted(entries.items()):
            yield dict(endpoint=ref.name, reason=reason, **dict(zip(names, key, strict=True)), n=n)
    if not np.array_equal(seen, ref.positive):
        raise ValueError("Missing positives")


def run(label):
    if (task_cpus() != 1 or shutil.disk_usage(REC).free < 200*2**30
            or digest(HERE/"PARTITION_PATHS.md") != LOCK):
        raise ValueError("Resource or protocol check failed")
    pins = validate_build()
    trace, = records("TRACE_inventory", experiment="R005", dataset="qfo")
    if digest(REC/"results/R005-qfo"/trace["receipt"]) != trace["sha256"]:
        raise ValueError("Different original trace")
    base = REC/"results"/label
    base.mkdir()
    clock = {}
    with timed(clock, "products"):
        bits = support.design()
        if bits["observed", "base"] != 1 or bits["observed", "full"] != 2:
            raise ValueError("Different original products")
        d = support.response.dataset("qfo")
        keys, masks = support.inventory(d)
        census, units = support.emit(d, keys, masks, bits)
        for name, data in (("masks", census), ("units", units)):
            actual = [dict(dataset="qfo", **{k: str(v) for k, v in row.items()}) for row in data]
            if actual != records("R910_"+name):
                raise ValueError("Different native cells")
    with timed(clock, "groups"):
        groups, donors = partitions(d), proposals(d)
        states = observed.evidence(d)
    with timed(clock, "histories"):
        result = []
        for r in d.refs:
            result.extend(describe(r, cache(d, "R005", r.name), states[r.name], groups[r.name],
                                   codes(keys, masks, r), donors[r.name]))
        table(base/"cells.tsv", result)
    inputs = ("R729_labels", "R789_layers", "R789b_incidence", "R910_masks", "R910_units",
              "R938_audit", "R938_units", "R816_scores", "R938_scores", "R909_design")
    write(base/"verified.json", dict(dataset="qfo", job=os.environ["SLURM_JOB_ID"],
          script=digest(__file__), pins=pins, lock=LOCK, trace=trace["sha256"], clock=clock,
          inputs={p: digest(HERE/(p+".tsv")) for p in inputs},
          files={"cells.tsv": digest(base/"cells.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1])
