"""R967. Balanced paired uncertainty and strict point checks for the median boundary."""
from statistics import mean

import numpy as np

from bridge_panel import anchor
from common import HERE
from endpoint_tables import keyed, values
from exchange_summary import interval, N
from matched_frontiers import score
from panel import aggregate, ENDPOINTS
from phase_effects import units, SIZES, DRAW
from report import table
from split_limit import RATES
from validation_register import check, records


SEED = 61967
RULES = ("original", "inclusive", "interior", "opposite", "all")


def panel(config, arms):
    base, orig, hist = (anchor(k) for k in ("R138", "R002", "historical"))
    current = aggregate(base)[config]
    start = aggregate({**base, **orig})[config]
    if set(arms) != set(RULES) or arms["original"] != base[config]:
        raise ValueError("Missing rule or different baseline")
    for rule in RULES:
        candidate = arms[rule]
        stats = aggregate({**base, config: candidate})[config]
        flags = {k+"_min_"+RATES[i]: min(candidate[e][i]-p[config][e][i] for e in ENDPOINTS)
                 for k, p in (("R138", base), ("R002", orig), ("historical", hist)) for i in (0, 2)}
        recall = [candidate[e][1]-base[config][e][1] for e in ENDPOINTS]
        gains = [candidate[e][1]-orig[config][e][1] >= .02 for e in ENDPOINTS]
        original = sum(gains) >= 2 and any(gains[:3]) and stats["mean_rank"] < start["mean_rank"]
        delta = stats["mean_F1"]-current["mean_F1"]
        no_loss = min(flags.values()) >= 0 and candidate["Three Kingdoms"][0] == 1
        passes = original and no_loss and delta >= .002
        yield dict(configuration=config, rule=rule, **stats, **flags, delta_mean=delta,
                   delta_rank=stats["mean_rank"]-current["mean_rank"], delta_recall=mean(recall),
                   min_recall=min(recall), original_objectives=int(original), no_loss=int(no_loss),
                   thresholds=int(passes), primary_pass=int(passes and rule == "inclusive"))


def verify_work():
    schedule = keyed(records("R964_work"), "dataset", "rule")
    profiles = records("R964_profiles")
    evidence = keyed(records("R965_evidence"), "dataset")
    if len(schedule) != 15 or len(evidence) != 3:
        raise ValueError("Missing search")
    summary = []
    for ds in ("ob", "three", "qfo"):
        asks = {k: schedule[ds, k] for k in RULES}
        baseline = asks["original"]
        trial = evidence[ds,]
        capacity = np.zeros((len(RULES), 3), np.int64)
        ambiguous = families = 0
        for r in profiles:
            if r["dataset"] != ds:
                continue
            size, missing, core, tie, slots, count = (int(r[k]) for k in
                    ("size", "missing", "inside", "tied", "slots", "families"))
            picked = core+slots
            if (picked != min(3, size) or size < 2 or tie < slots or core+tie > size
                    or min(slots, missing, count) <= 0 or core < 0):
                raise ValueError("Incompatible tie population")
            families += count
            if slots < tie:
                ambiguous += count
            reversed_added = min(slots, tie-slots)
            for i, (n, a) in enumerate(((picked, 0), (core+tie, tie-slots),
                                        (core if tie > slots else picked, 0),
                                        (picked, reversed_added), (size, size-picked))):
                capacity[i] += count*np.array([n, n*missing, a])
        row = asks["inclusive"]
        if (int(trial["tested"]) > int(trial["requests"])
                or int(trial["accepted"]) > int(trial["tested"])
                or int(trial["accepted"]) != int(trial["novel"])+int(trial["common"])):
            raise ValueError("Inconsistent nomination flow")
        for k in ("requests", "queries", "novel"):
            if int(trial[k]) != int(row[k])-int(baseline[k]):
                raise ValueError("Inconsistent boundary census")
        for i, name in enumerate(RULES):
            r = asks[name]
            for j, k in enumerate(("queries", "requests", "added")):
                if int(r[k]) != capacity[i, j]:
                    raise ValueError("Unaccounted query or request")
            if int(r["queries"])-int(baseline["queries"]) != int(r["added"])-int(r["dropped"]):
                raise ValueError("Different query turnover")
            ratios = {k+"_ratio": int(r[k])/int(baseline[k])
                      for k in ("queries", "requests", "requested_residues", "novel")}
            summary.append(dict(dataset=ds, rule=name, families=families, ambiguous=ambiguous,
                                fraction=ambiguous/families, **ratios))
    return schedule, summary


def paired(ep, weights, data, estimates, mode):
    rng = np.random.default_rng(SEED)
    n = len(weights)
    matrix = np.stack(data, axis=1)
    draws = []
    for i in range(0, N, 500):
        sample = rng.multinomial(n, np.full(n, 1/n), size=min(500, N-i))
        draws.append(score(ep, matrix, weights, sample))
    arr = np.concatenate(draws)
    for j, rule in enumerate(RULES):
        point = np.subtract(estimates[rule][ep], estimates["original"][ep])
        yield from interval(arr[:, j]-arr[:, 0], point, n, SEED, endpoint=ep, rule=rule, mode=mode)


def effects(mode, schedule):
    config = "OrthoHMM2-"+mode.capitalize()
    fixed = keyed(records("R668_scores", configuration=config, arm="recovery"), "endpoint")
    prior = keyed(records("R668_units", configuration=config), "endpoint", "index")
    coverage = keyed(records("R966_coverage", mode=mode), "rule", "dataset")
    raw = keyed(records("R966_units", mode=mode), "rule", "endpoint", "index")
    rows = keyed(records("R966_scores", mode=mode), "rule", "endpoint")
    if (len(coverage) != 15 or len(raw) != len(RULES)*sum(SIZES.values()) or len(rows) != 25
            or len(fixed) != 5 or len(prior) != 343):
        raise ValueError("Incomplete evaluation")
    anchors = {name: anchor(name)[config] for name in ("R138", "R002", "historical")}
    arms = {name: {} for name in RULES}
    points, draws = [], []
    for ep in ENDPOINTS:
        before = fixed[ep,]
        ds = before["dataset"]
        arrays = []
        for name in RULES:
            row = rows[name, ep]
            counts = [raw[name, ep, str(i)] for i in range(SIZES[ep])]
            old, new, weights, changes = units(ep, counts, prior, before, row)
            base = coverage["original", ds]
            cov = coverage[name, ds]
            if (row["dataset"] != ds or any(r["dataset"] != ds for r in counts)
                    or cov["novel"] != schedule[ds, name]["novel"] or int(cov["pairs_outside_final_groups"])):
                raise ValueError("Mismatched search or product")
            for level, k in (("calls", "predicted_cross_species_pairs"), ("members", "all_pairs")):
                lost, added = (int(cov[level+"_"+a]) for a in ("lost", "added"))
                if min(lost, added) < 0 or added-lost != int(cov[k])-int(base[k]):
                    raise ValueError("Inconsistent changes")
                if name == "original" and (lost or added):
                    raise ValueError("Changed sham")
            if not arrays and not np.array_equal(old, new):
                raise ValueError("Different controls")
            arrays.append(new)
            estimate = arms[name][ep] = values(row)
            delta = {label+"_"+k: x for label, ref in anchors.items()
                     for k, x in zip(RATES, np.subtract(estimate, ref[ep]), strict=True)}
            for k in RATES:
                check(delta["R138_"+k], row["delta_"+k], k)
            points.append(dict(mode=mode, rule=name, endpoint=ep, **dict(zip(RATES, estimate)),
                               **changes, marginal_precision=row["marginal_precision"], **delta))
        if ep in DRAW:
            draws.extend(paired(ep, weights, arrays, arms, mode))
    return list(panel(config, arms)), points, draws


def run():
    schedule, work = verify_work()
    table(HERE/"R967_work.tsv", work)
    results = [effects(m, schedule) for m in ("seq", "phy")]
    for name, pair in zip(("panel", "effects", "paired"), zip(*results, strict=True), strict=True):
        table(HERE/("R967_"+name+".tsv"), pair[0]+pair[1])


if __name__ == "__main__":
    run()
