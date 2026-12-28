"""R993. Verify positive-history margins and track actual split and donor outcomes."""
from collections import Counter, defaultdict
from itertools import product

from common import HERE
from endpoint_tables import keyed
from recall_points import KINDS, SCOPES
from report import table
from validation_register import check, records


QFO = ("VGNC", "SwissTrees", "TreeFam-A")
PARTITIONS = {"observed": 1, "no_large": 2, "no_medium": 4, "neither": 8}
DONORS = {"raw": 1, "slots": 2, "vacant": 4}
STAGES = ("refined", "candidates")
CODES = ("unit", "of", *STAGES, "native", "donor")
DETAIL = ("copy_or_refinement", "transient_cluster")
GROUPS = {reason: name for name, reasons in SCOPES.items() for reason in reasons}
ACTIONS = ("remaining", "refined", "candidates", "base", "full", "inside", "unresolved", "outside")
COHORTS = ("of_only", "neither")


def design():
    bits = {(r["policy"], r["stage"]): int(r["bit"]) for r in records("R909_design")}
    if (set(bits) != set(product(PARTITIONS, ("base", "full")))
            or set(bits.values()) != {2**i for i in range(8)}
            or bits["observed", "base"] != 1 or bits["observed", "full"] != 2):
        raise ValueError("Unknown split policy")
    return bits


def unpack(row):
    r = {k: int(row[k]) for k in (*CODES, "n")}
    if (r["unit"] < 0 or r["n"] <= 0 or r["of"] not in (0, 1)
            or not 0 <= r["native"] < 256 or any(not 0 <= r[k] < 16 for k in STAGES)
            or r["donor"] not in (0, 1, 3, 7) or r["native"] & 2 and r["donor"]
            or bool(r["native"] & 1) != (row["reason"] == "control_hit")):
        raise ValueError("Invalid incidence")
    r["reason"] = row["reason"]
    r["scope"] = GROUPS[r["reason"]]
    r["cohort"] = KINDS[3-(r["native"] & 2)-r["of"]]
    return r


def marginals(ep, rows):
    prior, part, native, donor = Counter(), Counter(), Counter(), Counter()
    for r in rows:
        j, n, mask = r["unit"], r["n"], r["native"]
        prior[j, r["reason"], r["cohort"]] += n
        for stage in STAGES:
            part[stage, r[stage], (mask & 3) + 4*r["of"]] += n
        native[j, mask] += n
        for rule, bit in DONORS.items():
            if r["donor"] & bit:
                donor[j, rule] += n
    a = records("R729_labels", endpoint=ep)
    b = records("R789b_incidence", endpoint=ep, label="positive")
    c = records("R910_units", endpoint=ep)
    d = [r for r in records("R938_units", endpoint=ep) if r["rule"] in DONORS]

    def compare(expected, got, name):
        if len(expected) != len(got) or any(got[k] != v for k, v in expected.items()):
            raise ValueError(("Different reconstruction", name, ep))

    def positive(data):
        return {k: v for k, v in data.items() if v}

    keyed(a, "index", "reason")
    keyed(b, "stage", "partition", "native")
    keyed(c, "unit", "mask")
    keyed(d, "unit", "rule")
    compare(positive({(int(r["index"]), r["reason"], k): int(r[k]) for r in a for k in KINDS}),
            prior, "history")
    compare({(r["stage"], int(r["partition"]), int(r["native"])): int(r["n"]) for r in b},
            part, "candidate")
    compare(positive({(int(r["unit"]), int(r["mask"])): int(r["tp"]) for r in c}), native, "output")
    compare(positive({(int(r["unit"]), r["rule"]): int(r["tp"])-int(r["old_tp"]) for r in d}),
            donor, "donor")
    totals = Counter()
    for (j, _), n in native.items():
        totals[j] += n
    if set(totals) != set(range(18 if ep == "SwissTrees" else 1)):
        raise ValueError("Missing scoring unit")
    return {j: (1/len(totals)/(n+4) if ep != "VGNC" else 1/n) for j, n in totals.items()}


def group(r):
    yield r["scope"]
    yield "total"
    if r["reason"] in DETAIL:
        yield r["reason"]


def path(r, policy, bits):
    can = bool(r["candidates"] & PARTITIONS[policy])
    final = bool(r["native"] & bits[policy, "full"])
    return dict(remaining=True, refined=bool(r["refined"] & PARTITIONS[policy]), candidates=can,
                base=bool(r["native"] & bits[policy, "base"]), full=final, inside=can and final,
                unresolved=can and not final, outside=not can and final)


def track(ep, rows, weights, bits):
    counts, masses = defaultdict(Counter), defaultdict(Counter)
    for r in rows:
        if r["cohort"] not in COHORTS:
            continue
        for name in group(r):
            for policy in PARTITIONS:
                key = r["cohort"], name, policy
                for action, flag in path(r, policy, bits).items():
                    if flag:
                        counts[key][action] += r["n"]
                        masses[key][action] += r["n"]*weights[r["unit"]]
    for cohort, name, policy in product(COHORTS, (*SCOPES, *DETAIL, "total"), PARTITIONS):
        key = cohort, name, policy
        n, mass = counts[key], masses[key]
        if name not in DETAIL:
            index, = records("R730_paths", endpoint=ep, scope=name)
            check(n["remaining"], index[cohort], name)
            check(mass["remaining"], index[cohort+"_mass"], name)
        for axis in (n, mass):
            check(axis["candidates"], axis["inside"]+axis["unresolved"], name)
            check(axis["full"], axis["inside"]+axis["outside"], name)
        yield dict(endpoint=ep, cohort=cohort, scope=name, policy=policy,
                   **{k: n[k] for k in ACTIONS}, **{k+"_mass": mass[k] for k in ACTIONS})


def offered(ep, rows, weights):
    counts, masses = defaultdict(Counter), defaultdict(Counter)
    for r in rows:
        if r["cohort"] not in COHORTS:
            continue
        for name in group(r):
            for rule, bit in DONORS.items():
                if r["donor"] & bit:
                    key = r["cohort"], name
                    counts[key][rule] += r["n"]
                    masses[key][rule] += r["n"]*weights[r["unit"]]
    for cohort, name in product(COHORTS, (*SCOPES, *DETAIL, "total")):
        n, mass = counts[cohort, name], masses[cohort, name]
        if not n["raw"] >= n["slots"] >= n["vacant"]:
            raise ValueError("Non-nested offers")
        yield dict(endpoint=ep, cohort=cohort, scope=name, **{k: n[k] for k in DONORS},
                   **{k+"_mass": mass[k] for k in DONORS})


def movements(ep, rows, weights, bits):
    prior = keyed(records("R816_scores", endpoint=ep), "policy", "stage")
    fp = records("R910_units", endpoint=ep)
    baseline = prior["observed", "full"]
    for policy, stage in bits:
        bit = bits[policy, stage]
        ref = prior[policy, stage]
        yes = [r for r in rows if r["native"] & bit and not r["native"] & 2]
        lost = [r for r in rows if not r["native"] & bit and r["native"] & 2]
        added = sum(r["n"] for r in yes)
        removed = sum(r["n"] for r in lost)
        plus = sum(int(c["fp"]) for c in fp if int(c["mask"]) & bit and not int(c["mask"]) & 2)
        minus = sum(int(c["fp"]) for c in fp if not int(c["mask"]) & bit and int(c["mask"]) & 2)
        shifts = (sum(r["n"]*weights[r["unit"]] for r in a) for a in (yes, lost))
        yield reconcile(ep, baseline, ref, policy, stage, added, removed, plus, minus, *shifts)
    for rule, bit in DONORS.items():
        ref, = records("R938_scores", endpoint=ep, rule=rule)
        if int(ref["lost_tp"]) or int(ref["removed_fp"]):
            raise ValueError("Non-additive proposals")
        yes = [r for r in rows if r["donor"] & bit]
        yield reconcile(ep, baseline, ref, rule, "donor", sum(r["n"] for r in yes), 0,
                        int(ref["added_fp"]), 0, sum(r["n"]*weights[r["unit"]] for r in yes), 0.)


def reconcile(ep, old, ref, policy, stage, added, lost, new_fp, removed_fp, gain, loss):
    check(int(old["tp"])+added-lost, ref["tp"], "TP")
    check(int(old["fp"])+new_fp-removed_fp, ref["fp"], "FP")
    change = {k: float(ref[k])-float(old[k]) for k in ("precision", "recall", "f1")}
    if abs(change["recall"] - (gain-loss)) > (1.0001e-8 if ep != "VGNC" else 1.e-12):
        raise ValueError("Smoothed recall balance")
    return dict(endpoint=ep, policy=policy, stage=stage, added_tp=added, lost_tp=lost,
                added_fp=new_fp, removed_fp=removed_fp, added_mass=gain, lost_mass=loss,
                **{"delta_"+k: v for k,v in change.items()})


def run():
    raw = records("R992_cells")
    keyed(raw, "endpoint", "reason", *CODES)
    if {r["endpoint"] for r in raw} != set(QFO):
        raise ValueError("Unknown endpoints")
    bits = design()
    paths, donors, results = [], [], []
    for ep in QFO:
        rows = [unpack(r) for r in raw if r["endpoint"] == ep]
        weights = marginals(ep, rows)
        paths.extend(track(ep, rows, weights, bits))
        donors.extend(offered(ep, rows, weights))
        results.extend(movements(ep, rows, weights, bits))
    for entry in results:
        e, tag = entry["endpoint"], entry["policy"]
        if entry["stage"] == "donor":
            n = sum(r[tag] for r in donors if r["endpoint"] == e and r["scope"] == "total")
        else:
            n = sum(r[entry["stage"]] for r in paths
                    if r["endpoint"] == e and r["policy"] == tag and r["scope"] == "total")
        check(n, entry["added_tp"], "strata")
    table(HERE/"R993_paths.tsv", paths)
    table(HERE/"R993_donors.tsv", donors)
    table(HERE/"R993_movements.tsv", results)


if __name__ == "__main__":
    run()
