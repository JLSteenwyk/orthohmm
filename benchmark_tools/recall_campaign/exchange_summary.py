"""R916. Check complete exchange panels and separate measured calls from limits."""
from itertools import product

import numpy as np

from common import HERE
from endpoint_tables import keyed, values
from matched_frontiers import score
from panel import aggregate, ENDPOINTS
from report import table
from split_limit import rates, QFO, PHY, RATES
from validation_register import check, records


GRAINS = ("candidate", "final")
RULES = ("all", "vacant", "unique")
TESTS = tuple(product(GRAINS, RULES))
N = 20000


def verify(rows):
    if set(rows) != set(TESTS):
        raise ValueError("Expected all six exchange strategies")
    for grain in GRAINS:
        a, v, u = (rows[grain, k] for k in RULES)
        fixed = ("block_sha", "blocks", "largest", "changed", "lose", "split", "both",
                 "occupied", "contested", "available")
        if any(a[k] != v[k] or a[k] != u[k] for k in fixed):
            raise ValueError("Different blocks")
        n = int(a["changed"]) - int(a["lose"]) - int(a["split"]) + int(a["both"])
        for r, loss in ((a, 0), (v, int(a["occupied"])), (u, int(a["contested"]))):
            n -= loss
            if not (0 <= n == int(r["blocks_accepted"]) <= int(r["blocks"])
                    and n <= int(r["added"]) <= int(r["available"])
                    and n <= int(r["members"]) and bool(n) == bool(int(r["added"]))):
                raise ValueError("Incorrect block substitution totals")
        if any(not int(u[k]) <= int(v[k]) <= int(a[k]) for k in ("added", "members")):
            raise ValueError("Non-nested vacancy rules")
    for rule in RULES:
        if int(rows["candidate", rule]["added"]) > int(rows["final", rule]["added"]):
            raise ValueError("Coarser selection exceeded relaxed result")


def counts(x):
    return np.array([int(x[k]) for k in ("tp", "fp", "fn")])


def balance(row, start, audit, synthetic=False):
    t, f = int(row["added_tp"]), int(row["added_fp"])
    n = int(audit["added"])
    if (min(t, f) < 0 or int(row["lost_tp"]) or int(row["removed_fp"])
            or int(row["retained_tp"]) != int(start["tp"])
            or int(row["retained_fp"]) != int(start["fp"])
            or not np.array_equal(counts(row), counts(start) + [t, f, -t])):
        raise ValueError("Replacement did not keep previous calls")
    if t+f:
        check(row["marginal_precision"], t/(t+f), "marginal precision")
    elif row["marginal_precision"] != "NA":
        raise ValueError("Empty marginal precision")
    if synthetic:
        if n != t+f or int(row["calls"]) != int(start["calls"]) + n:
            raise ValueError("Incomplete synthetic labeling")
    elif (n != int(row["added_unscored"]) + int(row["added_scored_keys"])
          or int(row["added_scored_keys"]) > t+f or int(row["added_unscored"]) < 0
          or int(row["unscored"]) != int(start["unscored"])+int(row["added_unscored"])):
        raise ValueError("Unaccounted additions")
    for k in RATES:
        check(row["delta_"+k], float(row[k])-float(start[k]), k)
    return values(row)


def interval(samples, point, n, seed, **label):
    lo, hi = np.quantile(samples, [.025, .975], axis=0)
    for j, field in enumerate(RATES):
        yield dict(**label, metric=field, n=n, mean=point[j], low=lo[j], high=hi[j],
                   replicates=N, seed=seed)


def synthetic():
    keys = ("taxa", "seed", "grain", "rule")
    audit = keyed(records("R915_audit"), *keys)
    data = keyed(records("R915_scores"), *keys)
    before = keyed(records("R793_scores", mode="phy", arm="recovery", scope="full",
                           policy="observed"), "taxa", "seed")
    seeds = sorted({j for _, j in before})
    if (len(seeds) != 8 or len(before) != 16 or len(data) != 96
            or data.keys() != audit.keys()):
        raise ValueError("Expected all stress cells")
    draws = np.random.default_rng(61914).integers(0, 8, (N, 8))
    for size in ("50", "51"):
        for j in seeds:
            verify({key:audit[(size, j, *key)] for key in TESTS})
        for grain, rule in (*TESTS, *((g, "optimistic") for g in GRAINS)):
            change = []
            for j in seeds:
                a = before[size, j]
                k = (size, j, grain, "all" if rule=="optimistic" else rule)
                b = data[k]
                axis = balance(b, a, audit[k], True)
                if (int(a["groups"]) < int(b["groups"]) or int(a["singletons"]) < int(b["singletons"])
                        or int(a["genes"]) != int(b["genes"])):
                    raise ValueError("Different membership universe")
                if rule=="optimistic":
                    t, f, m = int(b["tp"]), int(a["fp"]), int(b["fn"])
                    axis = (t/(t+f), t/(t+m), 2*t/(2*t+f+m))
                change.append(np.subtract(axis, values(a)))
            arr = np.asarray(change)
            yield from interval(arr[draws].mean(axis=1), arr.mean(axis=0), 8, 61914,
                                sample="stress"+size, grain=grain, rule=rule)


def real_metrics():
    obs = keyed(records("R816_scores", policy="observed", stage="full"), "endpoint")
    units = keyed(records("R816_units", policy="observed", stage="full"), "unit")
    audit = keyed(records("R914_audit"), "grain", "rule")
    rows = keyed(records("R914_scores"), "grain", "rule", "endpoint")
    swiss = keyed(records("R914_units"), "grain", "rule", "unit")
    verify(audit)
    if (len(rows), len(swiss), len(obs), len(units)) != (18, 108, 3, 18):
        raise ValueError("Incomplete QfO exchange")
    dist = np.random.default_rng(61913).multinomial(18, np.full(18, 1/18), N)
    full = np.array([counts(units[str(i),]) for i in range(18)])
    samples = score("SwissTrees", full[:, None, :], None, dist)[:, 0]
    results, intervals = [], []
    for grain, rule in (*TESTS, *((g, "optimistic") for g in GRAINS)):
        optimistic = rule == "optimistic"
        pick = (grain, "all" if optimistic else rule)
        detail = dict(grain=grain, rule=rule)
        for ep in QFO:
            before, after = obs[ep,], rows[(*pick, ep)]
            reported = balance(after, before, audit[pick])
            if ep == "SwissTrees":
                subgroup = np.array([counts(swiss[(*pick, str(j))]) for j in range(18)])
                root = full
            else:
                subgroup, root = counts(after)[None, :], counts(before)[None, :]
            if (not np.array_equal(subgroup.sum(axis=0), counts(after))
                    or not np.array_equal(root.sum(axis=0), counts(before))
                    or not np.array_equal(subgroup[:, 0]+subgroup[:, 2], root[:, 0]+root[:, 2])
                    or np.any(subgroup[:, :2] < root[:, :2])):
                raise ValueError("Inconsistent unit counts")
            if optimistic:
                subgroup[:, 1] = root[:, 1]
            point = rates(ep, subgroup[None, :, :2], root[:, 0]+root[:, 2])[0]
            if not optimistic:
                for x, y in zip(point, reported, strict=True):
                    check(x, y, ep)
            delta = point - values(before)
            if ep == "SwissTrees":
                arr = score(ep, subgroup[:, None, :], None, dist)[:, 0]
                intervals.extend(interval(arr-samples, delta, 18, 61913, sample=ep, **detail))
            results.append(dict(**detail, endpoint=ep, **dict(zip(RATES, point)),
                                **{"delta_"+k:v for k, v in zip(RATES, delta)}))
    return results, intervals


def benchmark(rows):
    def panel(label):
        names = {}
        for r in records("BENCHMARK_SUMMARY", experiment=label):
            name = r["mode"]
            names.setdefault(name, {})
            if r["benchmark"] in names[name]:
                raise ValueError("Duplicate benchmark")
            names[name][r["benchmark"]] = values(r)
        if len(names) != (10 if label=="R138" else 2) or any(set(z) != set(ENDPOINTS) for z in names.values()):
            raise ValueError("Incomplete panel")
        return names

    matched = panel("R138")
    controls = {i:panel(i)[PHY] for i in ("R002", "historical", "R138")}
    baseline = aggregate(matched)[PHY]
    prior = aggregate({**matched, **panel("R002")})[PHY]
    for ep in ("OrthoBench", "Three Kingdoms"):
        r, = records("R492_audit", mode="phy", arm="recovery", endpoint=ep)
        if int(r["species"]) >= 50:
            raise ValueError("Not an unchanged branch")
        for x, y in zip(values(r), matched[PHY][ep]):
            check(x, y, ep)
    grid = keyed(rows, "grain", "rule", "endpoint")
    if len(grid) != 24:
        raise ValueError("Wrong exchange grid")
    for grain, rule in (*TESTS, *((g, "optimistic") for g in GRAINS)):
        trial = {k:v.copy() for k, v in matched.items()}
        arm = trial[PHY]
        for ep in QFO:
            r = grid[grain, rule, ep]
            arm[ep] = values(r)
            for key, x, y in zip(RATES, arm[ep], matched[PHY][ep]):
                check(x-y, r["delta_"+key], key)
        current = aggregate(trial)[PHY]
        flags = {}
        for i, base in controls.items():
            diff = np.array([np.subtract(arm[k], base[k]) for k in ENDPOINTS])
            flags["minimum_dp_"+i] = diff[:, 0].min()
            flags["minimum_df_"+i] = diff[:, 2].min()
        summary = {k:current[k]-baseline[k] for k in ("mean_F1", "mean_rank")}
        gained = np.array([arm[k][1]-controls["R002"][k][1] >= .02 for k in ENDPOINTS])
        targets = bool(gained.sum() >= 2 and gained[:3].any())
        stable = min(flags.values()) >= 0 and arm["Three Kingdoms"][0] == 1
        lead = (grain, rule) == ("candidate", "vacant")
        guards = (targets and stable and current["mean_rank"] < prior["mean_rank"]
                  and summary["mean_F1"] >= .002)
        yield dict(grain=grain, rule=rule, primary=int(lead), **current,
                   delta_mean=summary["mean_F1"], delta_rank=summary["mean_rank"],
                   **flags, no_loss=int(stable), effect=int(summary["mean_F1"]>=.002),
                   recall_goal=int(targets), point_pass=int(guards), eligible=int(lead and guards))


def run():
    results, intervals = real_metrics()
    table(HERE/"R916_endpoints.tsv", results)
    table(HERE/"R916_panel.tsv", list(benchmark(results)))
    table(HERE/"R916_effects.tsv", intervals+list(synthetic()))


if __name__ == "__main__":
    run()
