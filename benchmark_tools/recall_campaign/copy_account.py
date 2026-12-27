"""R790. Separate potential family co-membership from actual, unmodified final calls."""
from itertools import product

from broad_report import MODES, SEEDS
from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import records


ENDPOINTS = ("VGNC", "SwissTrees", "TreeFam-A")
STAGES = ("refined", "candidates")
POLICIES = {2: "no_large", 4: "no_medium", 8: "neither"}


def matrix(rows, peer):
    out = {}
    for row in rows:
        label = row["label"]
        p, a, n = (int(row[key]) for key in ("partition", "native", "n"))
        key = (label, p, a)
        if (label not in ("positive", "negative") or n < 0 or key in out
                or not (0 <= p < (16 if peer else 4) and 0 <= a < (8 if peer else 4))
                or (n and label == "negative" and not (p or a))):
            raise ValueError("Invalid or duplicated incidence cell")
        out[key] = n
    if {k for k, _, _ in out} != {"positive", "negative"}:
        raise ValueError("Missing label")
    return out


def total(data, label, *, need=0, exclude=0, yes=0, no=0):
    return sum(n for (k, p, a), n in data.items()
               if k == label and p & need == need and not p & exclude
               and a & yes == yes and not a & no)


def verify(data, observed, native):
    n = total(data, "positive")
    if (n != int(observed["references"]) or
            total(data, "positive", need=1) != int(observed["supported"]) or
            total(data, "negative", need=1) != int(observed["fp"])):
        raise ValueError("Original partition differs")
    for i, row in enumerate(native):
        tp, fp, fn = (int(row[k]) for k in ("tp", "fp", "fn"))
        if (tp != total(data, "positive", yes=1 << i) or tp + fn != n or
                fp != total(data, "negative", yes=1 << i)):
            raise ValueError("Disagreement with native score")


def transitions(data, bit):
    # No implied complement of the union negative set: unlabelled pairs are not errors.
    if bit not in POLICIES:
        raise ValueError("Unknown ablation")
    for name, need, exclude in (("joint", bit | 1, 0), ("lost", 1, bit),
                                ("new", bit, 1), ("outside", 0, bit | 1)):
        for label in ("positive", "negative"):
            def count(yes=0, no=0):
                return total(data, label, need=need, exclude=exclude, yes=yes, no=no)

            yield dict(policy=POLICIES[bit], eligibility=name, label=label, n=count(),
                       control=count(1), recovery=count(2), retained=count(3),
                       recovered=count(2, 1), lost=count(1, 2), uncalled=count(no=3),
                       of_not_recovery=count(4, 2))


def qfo():
    result = []
    src = records("R789b_incidence")
    if {(r["endpoint"], r["stage"]) for r in src} != set(product(ENDPOINTS, STAGES)):
        raise ValueError("Incomplete QfO matrix")
    for endpoint, stage in product(ENDPOINTS, STAGES):
        data = matrix([r for r in src if r["endpoint"] == endpoint and r["stage"] == stage], True)
        ref, = records("R649_stages", block="control", endpoint=endpoint,
                       stage="seq" if stage == "refined" else "candidate")
        native = []
        for arm in ("control", "recovery", "external"):
            row, = records("R668_scores", endpoint=endpoint, arm=arm,
                           configuration=("OrthoFinder" if arm == "external" else "OrthoHMM2") + "-Phy")
            native.append(row)
        verify(data, ref, native)
        old = records("R729_labels", endpoint=endpoint)
        for yes, no, key in ((6, 0, "both"), (2, 4, "oh_only"), (4, 2, "of_only"), (0, 6, "neither")):
            for control in (True, False):
                hits = sum(int(r[key]) for r in old if (r["reason"] == "control_hit") == control)
                if hits != total(data, "positive", yes=yes + int(control), no=no + int(not control)):
                    raise ValueError("Different native overlap")
        for bit in POLICIES:
            result.extend(dict(endpoint=endpoint, stage=stage, **r) for r in transitions(data, bit))
    return result


def simulation(scores, changes, seeds=SEEDS):
    results = []
    src = keyed(scores, "seed", "taxa", "mode", "arm")
    moves = keyed(changes, "seed", "taxa", "mode")
    layers = keyed(records("R786_layers"), "seed", "taxa", "stage", "policy")
    dropped = keyed(records("R786_moves", before="broad", after="no_large"), "seed", "taxa", "stage")
    for seed, taxa, mode in product(map(str, seeds), ("50", "51"), MODES):
        key = seed, taxa, mode
        stage = seed, taxa, "refined" if mode == "seq" else "candidates"
        data = matrix(records("R788b_bins", seed=seed, taxa=taxa, mode=mode), False)
        original = layers[(*stage, "broad")]
        verify(data, dict(references=original["positive"], supported=original["present"], fp=original["other"]),
               [src[(*key, arm)] for arm in ("control", "recovery")])
        for r in transitions(data, 2):
            label, part = r["label"], r["eligibility"]
            prefix, suffix = ("positive", "tp") if label == "positive" else ("other", "fp")
            if part in ("lost", "new") and r["n"] != int(dropped[stage][prefix + "_" + part]):
                raise ValueError("Different eligibility movement")
            if total(data, label, yes=3) != int(moves[key]["retained_" + suffix]):
                raise ValueError("Different native overlap")
            del r["of_not_recovery"]
            results.append(dict(seed=seed, taxa=taxa, mode=mode, **r))
    return results


def run():
    cost = qfo()
    rescue = simulation(records("R706_scores", scope="shared48"),
                        records("R706_changes", scope="shared48", contrast="vs_control"))
    table(HERE / "R790_cost.tsv", cost)
    table(HERE / "R790_rescue.tsv", rescue)
