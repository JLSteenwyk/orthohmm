"""R989. Label-informed F1 and midrank limits with fixed error sets."""
from itertools import product
from statistics import mean

from boundary_table import LAYERS, N_UNITS, oracle, unit
from common import HERE
from endpoint_tables import keyed, values
from panel import ENDPOINTS, rank
from precision_headroom import TARGETS
from recall_points import SCOPES, assemble
from report import table
from second_limits import LEVELS
from validation_register import check, records


CLASSES = tuple(k for k in SCOPES if k != "ineligible")
RULES = ("peer_only", "all_missed")
GOALS = ("minimum", "above_of", "stretch")
METHODS = {"phy": "OrthoHMM2-Phy", "seq": "OrthoHMM2-Seq"}
PEER = "OrthoFinder-Phy"


def selected(mask):
    return tuple(k for j, k in enumerate(CLASSES) if mask & (1 << j))


def history(ep):
    a = assemble(records("R729_labels", endpoint=ep), records("R644c_origins", endpoint=ep))
    if ep == "Three Kingdoms":
        if len(a) != 255:
            raise ValueError("Incomplete BUSCO histories")
        a = a.sum(axis=0, keepdims=True)
    counts = keyed(records("R678_units", endpoint=ep), "index")
    if len(counts) != N_UNITS[ep] or len(a) != len(counts):
        raise ValueError("Wrong number of units")
    groups = []
    for i, row in enumerate(a):
        u = unit(counts[str(i),])
        hits = dict(zip(SCOPES, row, strict=True))
        check(row[:, :2].sum(), u["tp"], "TP")
        check(row[:, 2:].sum(), u["fn"], "FN")
        check(sum(hits[k][2:].sum() for k in CLASSES), u["all_eligible"], "available")
        groups.append((u, {k: (int(hits[k][2]), int(hits[k][2:].sum())) for k in CLASSES}))
    return groups


def historical(ep, groups, which, chosen):
    data = [dict(u, add=sum(pool[k][which] for k in chosen)) for u, pool in groups]
    return sum(r["add"] for r in data), oracle(ep, data, "add")


def limits():
    h = {e: history(e) for e in ENDPOINTS}
    for which, rule in enumerate(RULES):
        for mask in range(1 << len(CLASSES)):
            chosen = selected(mask)
            yield "phy", rule, str(mask), {e: historical(e, h[e], which, chosen) for e in ENDPOINTS}
    # The other studies use different definitions; no union of limits.
    family = keyed(records("R679_envelope", assumption="retain_f"), "layer", "endpoint")
    direct = keyed(records("R840_limits"), "mode", "existing", "layer", "endpoint")
    if len(family) != len(LAYERS)*5 or len(direct) != len(LEVELS)*20:
        raise ValueError("Missing comparison layers")

    def pair(r):
        return int(r["tp_added"]), values(r)

    for layer in LAYERS:
        yield "phy", "family", layer, {e: pair(family[layer, e]) for e in ENDPOINTS}
    for mode, include, layer in product(METHODS, ("0", "1"), LEVELS):
        yield mode, "direct_"+include, layer, {
            e: pair(direct[mode, include, layer, e]) for e in ENDPOINTS
        }


def score(methods, mode, rule, layer, data):
    method = METHODS[mode]
    group = dict(mode=mode, rule=rule, layer=layer)
    scores = []
    for ep, (n, (p, r, f)) in data.items():
        base = float(methods[method,][ep+"_F1"])
        if n < 0 or f < base - 1e-12:
            raise ValueError("Positive additions lowered the score")
        others = [float(v[ep+"_F1"]) for (k,), v in methods.items() if k != method]
        place = rank([*others, f], f)
        if not n:
            check(f, base, "uncorrected")
            check(place, methods[method,][ep+"_rank"], "original place")
        scores.append(dict(**group, endpoint=ep, tp_added=n, precision=p, recall=r, f1=f,
                           delta_f1=f-base, rank=place, met=int(f >= TARGETS[ep])))
    five = mean(x["f1"] for x in scores)
    place = mean(x["rank"] for x in scores)
    rival = float(methods[PEER,]["mean_F1"])
    scopes = selected(int(layer)) if rule in RULES else ()
    summary = dict(**group, classes=("|".join(scopes) or "none") if rule in RULES else None,
                   count=len(scopes) if rule in RULES else None, five=five, mean_rank=place,
                   endpoints_met=sum(x["met"] for x in scores), minimum=int(five >= .85 and place <= 3.),
                   above_of=int(five > rival and place <= 3.), stretch=int(five > .87 and place <= 2.))
    return scores, summary


def needed(profiles, rule, metric):
    block = {int(r["layer"]): r for r in profiles if r["rule"] == rule}
    if len(block) != 1 << len(CLASSES):
        raise ValueError("Incomplete subset grid")
    passing = [m for m, r in block.items() if r[metric]]
    required = None
    nmin = min((x.bit_count() for x in passing), default=None)
    if passing:
        common = set.intersection(*(set(selected(m)) for m in passing))
        required = "|".join(k for k in CLASSES if k in common) or "none"
    return dict(rule=rule, metric=metric, subsets=len(block), passing=len(passing), fewest=nmin,
                at_minimum=sum(x.bit_count() == nmin for x in passing), necessary=required)


def run():
    methods = keyed(records("R493_methods", panel="recovery"), "configuration")
    if len(methods) != 10:
        raise ValueError("Incomplete comparison panel")
    endpoints, profiles = [], []
    for args in limits():
        rows, summary = score(methods, *args)
        endpoints.extend(rows)
        profiles.append(summary)
    goals = [needed(profiles, r, g) for r, g in product(RULES, GOALS)]
    for name, data in (("endpoints", endpoints), ("profiles", profiles), ("goals", goals)):
        table(HERE/f"R989_{name}.tsv", data)


if __name__ == "__main__":
    run()
