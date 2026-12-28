"""R990. Recount the R989 limits from the length study and test complements."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import fsum

from common import HERE
from endpoint_tables import keyed
from panel import ENDPOINTS
from report import table
from validation_register import check, records


TAGS = ("control_hit", "candidate", "earlier_partition", "connected",
        "significant", "unscored_passing", "weak")
CLASSES = dict(control_hit="control_hit", membership="candidate", root_split="candidate",
               duplication="candidate", copy_or_refinement="earlier_partition",
               transient_cluster="earlier_partition", different_leiden="connected",
               discarded_edge="significant", missed_candidate_passes_hmm="unscored_passing",
               insufficient_direct_score="weak", within_species="ineligible", not_in_input="ineligible")
LABELS = ("both", "oh_only", "of_only", "neither")
RULES = ("all_missed", "peer_only")
M = ("precision", "recall", "f1")


def counts(ep):
    # Resolve per-family identities before pooling BUSCO in the scorer.
    from_length, earlier = Counter(), Counter()
    cells = records("R739_cells", endpoint=ep)
    keyed(cells, "index", "scope", "within", "short", "unequal", "indirect")
    for r in cells:
        for k in LABELS:
            q = int(r[k])
            if q < 0:
                raise ValueError("Negative observations")
            if q and k in LABELS[2:] and (
                    (r["within"] == "1" and ep != "OrthoBench") != (r["scope"] == "ineligible")):
                raise ValueError("Unresolved eligibility")
            from_length[int(r["index"]), r["scope"], k] += q
    by_unit = defaultdict(Counter)
    for r in records("R729_labels", endpoint=ep):
        i = int(r["index"])
        for k in LABELS:
            by_unit[i][k] += int(r[k])
            # R739 already pools BUSCO; audit all 255 separate families below.
            earlier[0 if ep == "Three Kingdoms" else i, CLASSES[r["reason"]], k] += int(r[k])
    if ep == "Three Kingdoms":
        moves = keyed(records("R720a_moves", endpoint=ep, mode="phy"), "index")
        rival = keyed(records("R668_units", endpoint=ep, configuration="OrthoFinder-Phy"), "index")
        if set(by_unit) != set(range(255)) or len(moves) != 255 or len(rival) != 255:
            raise ValueError("Incomplete family coverage")
        for i, obs in by_unit.items():
            old = moves[str(i),]
            check(sum(obs.values()), old["positives"], "BUSCO family")
            check(obs["both"]+obs["oh_only"], float(old["retained_tp"])+float(old["added_tp"]), "TP")
            check(obs["both"]+obs["of_only"], rival[str(i),]["tp"], "other TP")
    if from_length != earlier:
        raise ValueError("Different positive histories by unit")

    base = keyed(records("R678_units", endpoint=ep), "index")
    groups, eligible, census = defaultdict(Counter), Counter(), Counter()
    for (i, scope, label), n in from_length.items():
        j = str(0 if ep == "Three Kingdoms" else i)
        census[j, "tp" if label in LABELS[:2] else "fn"] += n
        if scope != "ineligible" and label in LABELS[2:]:
            eligible[j] += n
            groups[j][scope, label] += n
    for (j,), u in base.items():
        for k in ("tp", "fn"):
            check(census[j, k], u[k], k)
        check(eligible[j], u["all_eligible"], "eligible")
    score, = records("R668_scores", endpoint=ep, configuration="OrthoHMM2-Phy", arm="recovery")
    for k in ("tp", "fp", "fn"):
        check(sum(int(u[k]) for u in base.values()), score[k], k)
    return [(u, groups[j]) for (j,), u in base.items()]


def rescore(ep, units, scopes, rule):
    selected = ("of_only", "neither") if rule == "all_missed" else ("of_only",)
    plus = 0
    x = y = z = F()
    smooth = ep in ("SwissTrees", "TreeFam-A")
    for u, avail in units:
        n = sum(avail[k, tag] for k in scopes for tag in selected)
        plus += n
        tp, fp, fn, divisor = (int(u[k]) for k in ("tp", "fp", "fn", "divisor"))
        if not 0 <= n <= fn:
            raise ValueError("Addition exceeds available opportunities")
        if smooth:
            x += F(tp+n+2, tp+n+fp+4)
            y += F(tp+n+2, tp+fn+4)
        else:
            x += F(tp+n, divisor)
            y += F(fp, divisor)
            z += F(fn-n, divisor)
    if smooth:
        p, r = (round(float(v/len(units)), 8) for v in (x, y))
    else:
        p, r = float(x/(x+y)), float(x/(x+z))
    return plus, (p, r, 2/(1/p+1/r))


def check_scope(ep, units):
    # R730's unsmoothed masses exclude the constant term in smoothed recall.
    data = keyed(records("R730_paths", endpoint=ep), "scope")
    smooth = ep in ("SwissTrees", "TreeFam-A")
    total = sum(F(int(u["tp"])+int(u["fn"]), int(u["divisor"])) for u, _ in units)
    for k in TAGS:
        for tag in ("of_only", "neither"):
            mass = F()
            for u, avail in units:
                if smooth:
                    mass += F(avail[k, tag], int(u["tp"])+int(u["fn"])+4)/len(units)
                else:
                    mass += F(avail[k, tag], int(u["divisor"]))/total
            check(mass, data[k,][tag+"_mass"], "recall mass")


def midrank(methods, name, ep, value):
    votes = [float(r[ep+"_F1"]) for (key,), r in methods.items() if key != name]
    return 10 - sum((1 if v < value else .5 if v == value else 0) for v in votes)


def assessment(rows, rule, metric):
    # Each maximal omission must fail for the omitted class to be necessary.
    passed = {k for k, r in rows.items() if r[metric]}
    full = frozenset(TAGS)
    minimum, needed = None, None
    if passed:
        if full not in passed:
            raise ValueError("Full opportunity failed")
        minimum = min(map(len, passed))
        necessary = {k for k in TAGS if full-{k} not in passed}
        if necessary != set.intersection(*(set(k) for k in passed)):
            raise ValueError("Contradictory omission")
        needed = "|".join(k for k in TAGS if k in necessary) or "none"
    return dict(rule=rule, metric=metric, subsets=len(rows), passing=len(passed), fewest=minimum,
                at_minimum=sum(len(k) == minimum for k in passed), necessary=needed)


def scenarios():
    units = {e: counts(e) for e in ENDPOINTS}
    for ep in ENDPOINTS:
        check_scope(ep, units[ep])
    for rule in RULES:
        for size in range(8):
            for scopes in combinations(TAGS, size):
                code = sum(2**TAGS.index(k) for k in scopes)
                yield ("phy", rule, str(code)), scopes, {
                    e: rescore(e, units[e], scopes, rule) for e in ENDPOINTS
                }
    old = defaultdict(dict)
    for table_name in ("R679_envelope", "R840_limits"):
        for row in records(table_name):
            if table_name == "R679_envelope":
                if row["assumption"] != "retain_f":
                    continue
                group = ("phy", "family", row["layer"])
            else:
                group = (row["mode"], "direct_"+row["existing"], row["layer"])
            data = old[group]
            if row["endpoint"] in data:
                raise ValueError("Duplicate limit")
            data[row["endpoint"]] = int(row["tp_added"]), tuple(float(row[k]) for k in M)
    for group, data in old.items():
        yield group, None, data


def audit():
    methods = keyed(records("R493_methods", panel="recovery"), "configuration")
    targets = keyed(records("R648_targets"), "configuration", "metric")
    for (name,), stats in methods.items():
        scores = [float(stats[ep+"_F1"]) for ep in ENDPOINTS]
        places = [midrank(methods, name, ep, f) for ep, f in zip(ENDPOINTS, scores)]
        for ep, place in zip(ENDPOINTS, places):
            check(place, stats[ep+"_rank"], "original rank")
        check(fsum(scores)/5, stats["mean_F1"], "mean score")
        check(fsum(places)/5, stats["mean_rank"], "mean rank")
    keys = ("mode", "rule", "layer")
    detail = keyed(records("R989_endpoints"), *keys, "endpoint")
    profiles = keyed(records("R989_profiles"), *keys)
    if len(methods) != 10 or len(profiles) != 288 or len(detail) != 1440:
        raise ValueError("Missing panel cells")
    subsets, checks = defaultdict(dict), []
    for group, scopes, source in scenarios():
        mode, rule, layer = group
        method = "OrthoHMM2-"+mode.capitalize()
        initial = methods[method,]
        row = profiles.pop(group)
        nmet, error = 0, 0.
        ranks, scores = [], []
        for ep in ENDPOINTS:
            current = detail.pop((*group, ep))
            n, ref = source[ep]
            check(n, current["tp_added"], "additions")
            for key, z in zip(M, ref, strict=True):
                check(z, current[key], key)
                error = max(error, abs(z - float(current[key])))
            # Use the stored F1 for exact ties, after comparing its numerical value.
            f = float(current["f1"])
            scores.append(f)
            check(f-float(initial[ep+"_F1"]), current["delta_f1"], "gain")
            ranks.append(midrank(methods, method, ep, f))
            check(ranks[-1], current["rank"], "rank")
            meets = f >= float(targets[method, ep+"_F1"]["goal"])
            check(meets, current["met"], "endpoint")
            nmet += meets
        score, place = fsum(scores)/5, fsum(ranks)/5
        for key, value in (("five", score), ("mean_rank", place), ("endpoints_met", nmet)):
            check(value, row[key], key)
        good = place <= float(targets[method, "mean_rank"]["goal"])
        ok = dict(minimum=good and score >= float(targets[method, "mean_F1"]["goal"]),
                  above_of=good and score > float(methods["OrthoFinder-Phy",]["mean_F1"]),
                  stretch=place <= 2 and score > .87)
        for key, flag in ok.items():
            check(flag, row[key], key)
        if scopes is not None:
            if row["classes"] != ("|".join(scopes) or "none") or len(scopes) != int(row["count"]):
                raise ValueError("Wrong class identity")
            subsets[rule][frozenset(scopes)] = ok
        checks.append(dict(mode=mode, rule=rule, layer=layer, endpoints=len(source), max_error=error,
                           scores_match=1, ranks_match=1, decisions_match=1))
    if detail or profiles:
        raise ValueError("Unexpected profile")
    goals = keyed(records("R989_goals"), "rule", "metric")
    for rule in RULES:
        for metric in ("minimum", "above_of", "stretch"):
            decision = assessment(subsets[rule], rule, metric)
            expected = {k: "NA" if v is None else str(v) for k, v in decision.items()}
            if expected != goals.pop((rule, metric)):
                raise ValueError("Different requirements")
    if goals:
        raise ValueError("Extra goals")
    return checks


def run():
    table(HERE/"R990_checks.tsv", audit())


if __name__ == "__main__":
    run()
