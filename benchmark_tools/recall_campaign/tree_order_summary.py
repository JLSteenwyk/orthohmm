"""R972. Joint readback of the FastTree factorial and targeted repetitions."""
from collections import defaultdict
from itertools import product

from common import HERE
from endpoint_tables import keyed
from report import table
from representation_summary import one_score
from simulate_check import canonical
from tie_effects import distance
from validation_register import M, records


DIRECTIONS = ("matched", "genes")
SWITCH = {"control":"T", "recovery":"RT"}


def grids():
    cases = keyed(records("R969_cases"), "case", "arm")
    trials = keyed(records("R969_plans"), "case", "arm", "family")
    cells = keyed(records("R969_grid"), "case", "arm", "family", "order", "tokens")
    before = keyed(records("R897_artifacts", mode="phy", switch="sham"), "case", "arm", "kind")
    if (len(cases) != 160 or len(cells) != 4*len(trials) or len(before) != 320
            or set(cases) != {k[:2] for k in before}):
        raise ValueError("Wrong cohort")
    for key, r in cases.items():
        for kind in DIRECTIONS:
            a = before[(*key, kind)]
            if (a["unrooted"] != r[kind] or int(r["discordant"]) != (r["matched"] != r["genes"])
                    or r["trees"] != a["trees"]):
                raise ValueError("Wrong historical comparison")
    if {key[:2] for key in trials} != {key for key, r in cases.items() if r["discordant"] == "1"}:
        raise ValueError("Selected by something other than unrooted discrepancy")
    comparisons = defaultdict(list)
    results = []
    for key, p in trials.items():
        if p["genes_tree"] == p["matched_tree"] or p["genes_order"] == p["matched_order"]:
            raise ValueError("Expected disagreement")
        for order, tokens in product(DIRECTIONS, repeat=2):
            t = cells[(*key, order, tokens)]
            row = int(t["topology"] == p[order+"_tree"])
            label = int(t["topology"] == p[tokens+"_tree"])
            if (row != int(t["follows_order"]) or label != int(t["follows_tokens"])
                    or (order == tokens and not row)):
                raise ValueError("Original topology or crossed result not verified")
            if order != tokens:
                comparisons[(*key[:2], tokens)].append((key[-1], t["topology"]))
                results.append(dict(case=key[0], arm=key[1], family=key[2], kind=tokens,
                                    follows_order=row, follows_tokens=label, neither=int(not (row or label))))
    return comparisons, results


def verify_moves(old, new, comparison, label):
    n = 0
    for key in ("tp", "fp"):
        plus, minus = [int(comparison[label+"_"+action+"_"+key]) for action in ("added", "lost")]
        if min(plus, minus) < 0 or minus > int(old[key]) or int(old[key])+plus-minus != int(new[key]):
            raise ValueError("Movement does not balance")
        n += plus+minus
    if (n == 0) != (old["calls"] == new["calls"]):
        raise ValueError("Digest inconsistent with difference")
    return n


def contrast(name, own, old, other, row, movements, baseline):
    den = int(own["tp"])+int(own["fn"])
    for sample in (own, old, other, row):
        one_score(sample, den)
    remaining = distance(movements, old, other, row)
    if (remaining["original"] != int(baseline["remaining"])
            or verify_moves(old, row, movements, "previous") != remaining["switched"]
            or verify_moves(other, row, movements, "other") != remaining["remaining"]):
        raise ValueError("Discrepant residual")
    original = verify_moves(own, row, movements, "own")
    return dict(comparison=name, previous=remaining["original"], resolved=remaining["resolved"],
                induced=remaining["induced"], remaining=remaining["remaining"], vs_own=original,
                **{"vs_"+k+"_"+m:float(row[m])-float(r[m])
                   for k, r in (("own", own), ("prior", old), ("opposite", other)) for m in M})


def summarize():
    targets, tested = grids()
    fields = ("case", "arm", "kind")
    attempts, scores, tags, pairs = (keyed(records(k), *fields) for k in
            ("R970_attempts", "R971_scores", "R971_artifacts", "R971_contrasts"))
    prior, info, contrasts = (keyed(records(k, mode="phy"), *fields, "switch") for k in
            ("R897_scores", "R897_artifacts", "R898_details"))
    if (len(targets) != 12 or any(set(t) != set(targets) for t in (attempts, scores, tags, pairs))):
        raise ValueError("Missing targeted CLI result")
    rows = []
    for key, t in sorted(targets.items()):
        case, arm, kind = key
        partner = DIRECTIONS[1-DIRECTIONS.index(kind)]
        sham = prior[(*key, "sham")]
        other = prior[case, arm, partner, "sham"]
        command = (*key, SWITCH[arm])
        trial = attempts[key]
        tag = tags[key]
        before = info[command]
        expected = ("hits", "edges", "candidates", "guide", "aligned", "trees", "reps",
                    "exchangeable", "old_queries", "new_queries")
        if ((trial["status"], trial["mode"], trial["cpus"], trial["switch"], trial["code"])
                != ("complete", "phy", "4", SWITCH[arm], "0")
                or any(tag[k] != before[k] for k in expected)
                or tag["target_trees"] != canonical(sorted(t)) or int(tag["targets"]) != len(t)
                or tag["calls"] != scores[key]["calls"]):
            raise ValueError("Different treatment boundaries")
        changes = contrast(SWITCH[arm], sham, prior[command], other, scores[key], pairs[key], contrasts[command])
        rows.append(dict(case=case, kind=kind, arm=arm, phase=sham["phase"], targets=len(t), **changes))
    totals = []
    for arm, kind in product(SWITCH, DIRECTIONS):
        for phase in ("final", "additional_large"):
            previous = [v for (c, a, k, t), v in contrasts.items()
                        if (a, k, t, v["phase"]) == (arm, kind, SWITCH[arm], phase)]
            subset = [r for r in rows if (r["arm"], r["kind"], r["phase"]) == (arm, kind, phase)]
            original = sum(int(r["remaining"]) for r in previous)
            same = original-sum(r["previous"] for r in subset)
            if len(previous) != (70 if phase == "final" else 10) or same < 0:
                raise ValueError("Missing comparison history")
            totals.append(dict(phase=phase, kind=kind, arm=arm, cases=len(previous), prior=original,
                          targeted=len(subset), resolved=sum(r["resolved"] for r in subset),
                          induced=sum(r["induced"] for r in subset),
                          remaining=sum(r["remaining"] for r in subset), not_retested=same))
    return tested, rows, totals


def run():
    for k, data in zip(("order", "residuals", "scope"), summarize(), strict=True):
        table(HERE/("R972_"+k+".tsv"), data)


if __name__ == "__main__":
    run()
