"""R1020. Native Phy evidence, conserving the R699/R700 paired transitions."""
from collections import Counter, defaultdict
from itertools import product
from re import fullmatch

from common import HERE
from endpoint_tables import keyed
from report import table
from tier_report import COMP, FIELDS, HIGH, ISLAND, MEDIUM, basis
from validation_register import records


ROUTES = {"speciation": HIGH, "conflict": MEDIUM, "single_copy": HIGH, COMP: COMP, ISLAND: ISLAND}
MAPPING = {"none": "none", **ROUTES}
ARMS = {"control": "before", "recovery": "after"}
COUNT_FIELDS = ("families", "trees", "one_species", "single_copy", "within", "cross",
                "predictions", "bypass_pairs", "removed")
PROOF_FIELDS = ("calls", "confidence", "joins", "search", "predictions", "cross")


def check(test, msg):
    if not test:
        raise ValueError(msg)


def binding(proof, reference):
    for k in ("nodes", "groups", "candidates", "inside_sha256"):
        check(fullmatch("[0-9a-f]{64}", proof[k]), "Invalid digest")
    for k in PROOF_FIELDS:
        check(proof[k] == reference[k], "Wrong R699/R700 arm")
    c = {k: int(proof[k]) for k in COUNT_FIELDS}
    check(min(c.values()) >= 0 and c["predictions"] == c["within"] + c["cross"]
          and c["single_copy"] + c["trees"] + c["one_species"] == c["families"]
          and c["single_copy"] <= c["bypass_pairs"] <= c["within"]
          and (c["single_copy"] > 0) == (c["bypass_pairs"] > 0), "Invalid counts")


def key(row):
    return row["dataset"], row.get("condition", "qfo"), row.get("seed", "0")


def collapse(data, split):
    """Aggregate old directions or new classes, retaining all paired transitions."""
    unique = ("before", "after") if split else ("before", "after", "directions")
    groups = Counter()
    for row in keyed(data, *unique).values():
        if split:
            a, b = row["before"], row["after"]
            check(a in MAPPING and b in MAPPING and (a == "single_copy") == (b == "single_copy"),
                  "Unstable single-copy bypass")
            row = dict(row, before=MAPPING[a], after=MAPPING[b], directions="0")
        for name, value in zip(FIELDS, basis(row), strict=True):
            groups[row["before"], row["after"], name] += int(value)
    return dict(groups)


def totals(data, field):
    return {name: sum(int(row[name]) for row in data if field is None or row["route"] == field)
            for name in FIELDS}


def fraction(x, n):
    return x / n if n else None


def shares(routes):
    counts = {label: totals(routes, label)["predicted"] for label in ROUTES}
    high = counts["speciation"] + counts["single_copy"]
    extra = counts[COMP] + counts[ISLAND]
    absent = counts["single_copy"] + extra
    total = sum(counts.values())
    return dict(predicted=total, tree=total-absent, high=high, single_copy=counts["single_copy"],
                joined=extra, without_tree=absent, frac_without_tree=fraction(absent, total),
                frac_high_no_tree=fraction(counts["single_copy"], high))


def verify(rows, old, proofs):
    check(collapse(rows, True) == collapse(old, False), "Paired evidence or labels differ")
    catalog = {}
    for arm, field in ARMS.items():
        proof = proofs[arm]
        data = []
        for route in ROUTES:
            values = [r for r in rows if r[field] == route]
            data.append(dict(route=route, **totals(values, None)))
        summary = shares(data)
        check((summary["predicted"], summary["joined"], summary["single_copy"]) ==
              tuple(int(proof[k]) for k in ("predictions", "cross", "bypass_pairs")),
              "Different output counts")
        catalog[arm] = data
    return catalog


def audit(proofs, changes, saved, bins):
    linked = {(key(r), r["arm"]): r for r in saved}
    check(len(linked) == len(proofs) == len(saved) == 162, "Wrong inventory")
    keyed(proofs, "dataset", "condition", "seed", "arm")
    by_case = defaultdict(dict)
    for r in proofs:
        cell = key(r)
        binding(r, linked[cell, r["arm"]])
        by_case[cell][r["arm"]] = r
    new, prior = defaultdict(list), defaultdict(list)
    for source, target in ((changes, new), (bins, prior)):
        for row in source:
            target[key(row), row.get("endpoint", "simulation")].append(row)
    check(new.keys() == prior.keys() and len(new) == 83 and set(by_case) == {k[0] for k in new},
          "Missing assessment")
    pool = defaultdict(list)
    for (cell, endpoint), rows in new.items():
        i, condition, _ = cell
        left, right = by_case[cell]["control"], by_case[cell]["recovery"]
        check(all(left[k] == right[k] for k in ("search", "candidates", "families", "trees",
                                                 "one_species", "single_copy", "bypass_pairs")),
              "Different candidate sets")
        if i != "qfo":
            check(endpoint == "simulation" and all(int(r["unlabelled"]) == 0 for r in rows),
                  "Missing simulated truth")
        verified = verify(rows, prior[cell, endpoint], by_case[cell])
        for arm, counts in verified.items():
            pool[i, condition, endpoint, arm].append(counts)

    detail, results = [], []
    for (i, condition, endpoint, arm), cases in sorted(pool.items()):
        check(len(cases) == {"qfo": 1, "final": 10, "additional_large": 5}[i], "Changed design")
        context = dict(dataset=i, condition=condition, endpoint=endpoint, arm=arm, cases=len(cases))
        values = [r for c in cases for r in c]
        data = [dict(**context, route=route, **totals(values, route)) for route in ROUTES]
        detail.extend(data)
        results.append(dict(**context, **shares(data)))
    for arm, route in product(ARMS, ROUTES):
        qfo = [r for r in detail if r["dataset"] == "qfo" and r["arm"] == arm and r["route"] == route]
        check({r["endpoint"] for r in qfo} == {"VGNC", "SwissTrees", "TreeFam-A"}
              and len({r["predicted"] for r in qfo}) == 1, "Different QfO prediction counts")
    check(len(results) == 24 and len(detail) == 120, "Missing design conditions")
    return results, detail


def run():
    summaries, calls = audit(records("R1019_proofs"), records("R1019_transitions"),
                            records("R699_proof") + records("R700_proof"),
                            records("R699_bins") + records("R700_bins"))
    table(HERE / "R1020_shares.tsv", summaries)
    table(HERE / "R1020_routes.tsv", calls)
