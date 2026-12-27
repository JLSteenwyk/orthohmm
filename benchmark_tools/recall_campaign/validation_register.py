"""R719. Comparable columns, not pooled studies: frozen recovery vs same-mode control."""
from itertools import product
from math import isclose
from statistics import mean

from common import HERE
from endpoint_tables import keyed
from panel import rows
from report import table


M = ("precision", "recall", "f1")
MODES = ("seq", "phy")
C = ("retained_tp", "retained_fp", "added_tp", "added_fp", "lost_tp", "removed_fp")


def records(name, **filters):
    return [r for r in rows(HERE / (name + ".tsv"))
            if all(r[k] == v for k, v in filters.items())]


def check(x, y, field):
    if not isclose(float(x), float(y), rel_tol=0, abs_tol=1.e-12):
        raise ValueError((field, x, y))


def axis(a, b, delta, low, high):
    check(float(b) - float(a), delta, "change")
    lo, hi = (None if v in (None, "NA") else float(v) for v in (low, high))
    if ((lo is None) != (hi is None) or (lo is not None and not -1 <= lo <= hi <= 1)
            or not all(0 <= float(v) <= 1 for v in (a, b))):
        raise ValueError("Invalid rates or interval")
    return float(a), float(b), float(delta), lo, hi


def movement(r):
    # Accept counts stored as decimal strings, not rounded proportions.
    counts = {}
    for k in C:
        x = float(r["removed_tp" if k == "lost_tp" and "removed_tp" in r else k])
        if not x.is_integer() or x < 0:
            raise ValueError(("Invalid labels", k, x))
        counts[k] = int(x)
    return counts


def verify_counts(changes, a, b):
    for metric, loss in (("tp", "lost_tp"), ("fp", "removed_fp")):
        common = changes["retained_" + metric]
        check(common + changes[loss], a[metric], "control " + metric)
        check(common + changes["added_" + metric], b[metric], "recovery " + metric)
    check(float(a["tp"]) + float(a["fn"]), float(b["tp"]) + float(b["fn"]), "positive labels")


def entry(tier, study, setting, mode, unit, estimate, replicate, n, source, counts, axes):
    data = dict(tier=tier, study=study, setting=setting, mode=mode, product=unit,
                estimator=estimate, resample_unit=replicate, n=n, source=source)
    if set(axes) != set(M) or any((values[3] is None) != (n is None) for values in axes.values()):
        raise ValueError("Incomplete axis")
    for metric in M:
        for field, val in zip(("control", "recovery", "delta", "low", "high"), axes[metric], strict=True):
            data[metric + "_" + field] = val
    data.update(movement(counts))
    gained = data["added_tp"] + data["added_fp"]
    data["raw_addition_ppv"] = data["added_tp"] / gained if gained else None
    weighted = setting == "OrthoBench"
    ppv = counts.get("marginal_precision", data["raw_addition_ppv"])
    data["addition_ppv"] = float(ppv) if ppv not in ("NA", None) else None
    data["addition_weight"] = "inverse_size_minus_one" if weighted else "unit"
    if (data["addition_ppv"] is None) != (not gained):
        raise ValueError("Undefined addition PPV")
    if not weighted and gained:
        check(data["raw_addition_ppv"], data["addition_ppv"], "PPV")
    # The sign is descriptive. It is not determined by interval overlap.
    data["precision_loss"] = data["precision_delta"] < 0.
    data["recall_loss"] = data["recall_delta"] < 0.
    data["f1_loss_gt_half_pp"] = data["f1_delta"] < -.005
    return data


def principal():
    units = {"OrthoBench": ("family", 70, "inverse_size_minus_one"),
             "VGNC": ("linked_labels", None, "curated_pairs"),
             "SwissTrees": ("family", 18, "smoothed_macro_axes"),
             "TreeFam-A": ("pooled_reference", None, "smoothed_pooled"),
             "Three Kingdoms": ("BUSCO", 255, "pooled_pairs")}
    raw = keyed(records("R492_audit"), "endpoint", "mode", "arm")
    for r in records("R493_deltas"):
        name, mode = r["endpoint"], r["mode"]
        unit, n, kind = units[name]
        verify_counts(movement(r), raw[name, mode, "control"], raw[name, mode, "recovery"])
        axes = {m: axis(*(r[m + "_" + s] for s in ("original", "recovery", "delta", "low", "high")))
                for m in M}
        yield entry("development", "principal", name, mode, r["product"], kind, unit, n,
                    "R492/R493", r, axes)


def product_name(mode):
    return "native" if mode == "phy" else "membership"


def transfer():
    data = keyed(records("R158_scores"), "mode", "arm")
    for r in records("R158_paired"):
        mode = r["mode"]
        a, b = [data[mode, arm] for arm in ("control", "recovery")]
        verify_counts(movement(r), a, b)
        axes = {m: axis(a[m], b[m], r["d_" + m], r["lower_" + m], r["upper_" + m]) for m in M}
        yield entry("transfer", "YGOB", "all", mode, product_name(mode), "pooled_pairs",
                    "pillar", int(a["pillars"]), "R158", r, axes)
    scores = keyed(records("R510_scores", subset="high", scope="pooled"), "dataset", "mode", "endpoint", "arm")
    estimates = keyed(records("R511_intervals", subset="high", against="original"),
                      "dataset", "mode", "endpoint", "metric")
    for dataset, mode in product(("plant", "fish"), MODES):
        endpoint = product_name(mode)
        tag = dataset, mode, endpoint
        a, b = [scores[tag + (arm,)] for arm in ("original", "recovery")]
        verify_counts(movement(b), a, b)
        axes = {}
        for m in M:
            r = estimates[tag + (m,)]
            check(a[m], r["reference"], m)
            check(b[m], r["recovery"], m)
            check(r["valid"], r["resamples"], "valid draws")
            axes[m] = axis(a[m], b[m], r["delta"], r["lo"], r["hi"])
        yield entry("transfer", "AtAlpha" if dataset == "plant" else "TGD", "high", mode,
                    endpoint, "within_pillar", "50_pillars", int(r["blocks"]), "R510/R511", b, axes)


def simulations():
    repeated = keyed(records("R716b_counts"), "phase", "mode", "condition", "seed", "arm")
    for label, phase in (("R150", "final"), ("R152", "additional_large")):
        summary = keyed(records("R166_clusters", panel=phase), "mode", "metric")
        changes = keyed(records("R166_changes", panel=phase), "mode", "condition")
        for mode in MODES:
            points = keyed(records(label + "_conditions", mode=mode), "condition")
            for c in ["all", *sorted(k[0] for k in points)]:
                moves = changes[mode, c]
                keys = [k[:4] for k in repeated if k[0] == phase and k[1] == mode
                        and (c == "all" or k[2] == c) and k[4] == "original"]
                n = len({k[3] for k in keys})
                check(len(keys), moves["n"], "case count")
                values = {arm: [repeated[k + (arm,)] for k in keys] for arm in ("original", "recovery")}
                sums = [{k: sum(int(r[k]) for r in arm) for k in ("tp", "fp", "fn")} for arm in values.values()]
                verify_counts(movement(moves), *sums)
                axes = {}
                for m in M:
                    a, b = [mean(float(v[m]) for v in arm) for arm in values.values()]
                    if c == "all":
                        r = summary[mode, m]
                        check(n, r["seeds"], "seeds")
                        axes[m] = axis(r["control"], r["selected"], r["delta"], r["low"], r["high"])
                    else:
                        r = points[c,]
                        check(n, r["paired"], "paired")
                        axes[m] = axis(*(r[k + "_" + m] for k in ("control", "candidate", "d", "lo", "hi")))
                    check(a, axes[m][0], "regenerated control")
                    check(b, axes[m][1], "regenerated recovery")
                    check(moves["d_" + m], axes[m][2], "paired effect")
                yield entry("post_lock", "Zombi_70" if phase == "final" else "Zombi_10",
                            c, mode, product_name(mode), "seed_mean", "seed", n,
                            label + "/R166/R716b", moves, axes)


def stress():
    intervals = keyed(records("R466_intervals", block="all", baseline="control", method="recovery",
                              endpoint="native"), "taxa", "condition", "metric")
    for size, rate in product(("24", "44"), ("moderate", "accelerated")):
        axes = {}
        group = intervals[size, rate, "precision"]
        for m in M:
            r = intervals[size, rate, m]
            if movement(r) != movement(group):
                raise ValueError("Founder counts")
            axes[m] = axis(*(r[k] for k in ("control", "candidate", "mean", "lo", "hi")))
        yield entry("stress", "founder_" + size, rate, "phy", "native", "seed_mean", "seed",
                    int(group["pairs"]), "R466", group, axes)

    estimates = keyed(records("R487_intervals", effect="recovery", before_arm="control"),
                      "mode", "before_scope", "before_context", "measure")
    for mode, scope, order in product(MODES, ("full24", "sparse12", "shared12"), ("plain", "moved")):
        criteria = dict(mode=mode, scope=scope, context=order)
        scores = keyed(records("R487_scores", **criteria), "seed", "arm")
        comparisons = records("R487_contrasts", effect="recovery", **criteria)
        arms = [[scores[x["seed"], arm] for x in comparisons] for arm in ("control", "recovery")]
        if len(scores) != len(comparisons) * 2 or len({x["seed"] for x in comparisons}) != 8:
            raise ValueError("Missing or repeated order runs")
        for change, before, after in zip(comparisons, *arms, strict=True):
            verify_counts(movement(change), before, after)
        pooled = {k: sum(int(x[k]) for x in comparisons) for k in C}
        axes = {}
        for m in M:
            r = estimates[mode, scope, order, m]
            check(r["n"], len(comparisons), "order seed count")
            a, b = [mean(float(v[m]) for v in arm) for arm in arms]
            axes[m] = axis(a, b, r["mean"], r["lo"], r["hi"])
        yield entry("stress", "order_" + scope, order, mode, product_name(mode), "seed_mean",
                    "seed", len(comparisons), "R487", pooled, axes)


def run():
    rows = [*principal(), *transfer(), *simulations(), *stress()]
    if len(keyed(rows, "study", "setting", "mode")) != 54:
        raise ValueError("Incomplete register")
    table(HERE / "R719_contrasts.tsv", rows)


if __name__ == "__main__":
    run()
