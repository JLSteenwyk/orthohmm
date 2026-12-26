"""Empirical precision-constrained development envelopes; never a selector.

Compare only like modes. Each row refers to one global rule, never the
per-endpoint winner. Distinguish QfO-only, membership-held-fixed projections.
"""
from argparse import ArgumentParser
from collections import defaultdict
from statistics import mean

from common import HERE, digest
from checkpoints import CHECKPOINTS, compose
from panel import ENDPOINTS, load, prf, rows
from report import baseline_panel, table
from screen_report import accept

PAIR_ONLY = {"R170", "R194", "R195b", "R205b", "R270", "R432", "R441i", "R476", "R479",
             "R534i", "R552"}
SIMULATION_ONLY = {"R312", "R378"}
HOLD = ("OrthoBench", "Three Kingdoms")
FIELDS = ("precision", "recall", "f1")


def screen_key(row, modes):
    if "mode" in row:
        return row["mode"], row["experiment"]
    if len(modes) != 1:
        raise ValueError("Cannot infer mode from a mixed screen")
    return next(iter(modes)), row["experiment"]


def trials(label, baseline, frozen):
    cohorts = defaultdict(dict)
    for row in rows(HERE / (label+"_scores.tsv")):
        mode, key, ep = row["mode"], row["experiment"], row["endpoint"]
        name = "OrthoHMM2-"+mode.title()
        results = cohorts[mode, key]
        if ep in results or ep not in ENDPOINTS:
            raise ValueError((label, mode, key, ep))
        value = tuple(float(row[k]) for k in FIELDS)
        if not all(0 <= x <= 1 for x in value) or abs(prf(*value[:2])[2]-value[2]) > 1e-11:
            raise ValueError("Not an F1 score")
        for arm, prefix in ((baseline, ""), (frozen, "vs_selected_")):
            if prefix and prefix+"delta_f1" not in row:
                continue
            for i, k in enumerate(FIELDS):
                if abs(value[i]-arm[name][ep][i]-float(row[prefix+"delta_"+k])) > 1e-14:
                    raise ValueError((label, mode, key, ep, prefix+k))
        results[ep] = value
    check = {}
    modes = {mode for mode, _ in cohorts}
    for row in rows(HERE / (label+"_screen.tsv")):
        item = screen_key(row, modes)
        if item in check:
            raise ValueError("Duplicate arm")
        check[item] = float(row["mean_F1"])
    if check.keys() != cohorts.keys():
        raise ValueError("Score-screen discrepancy")
    for (mode, key), values in cohorts.items():
        missing = set(ENDPOINTS)-values.keys()
        if missing != (set(HOLD) if label in PAIR_ONLY else set()):
            raise ValueError("Incomplete screen")
        if missing:
            if mode != "phy":
                raise ValueError("Not a native-pair method")
            values.update({ep: frozen["OrthoHMM2-Phy"][ep] for ep in missing})
        if abs(check[mode, key]-mean(v[2] for v in values.values())) > 1e-14:
            raise ValueError("Mean inconsistent with source")
        yield mode, key, values


def point(scope, label, mode, key, values, references):
    p, r, f = zip(*(values[k] for k in ENDPOINTS))
    ref = "OrthoHMM2-"+mode.title()
    out = dict(scope=scope, mode=mode, run=label, experiment=key,
               mean_P=mean(p), mean_R=mean(r), mean_F1=mean(f),
               primary_F1=mean(f[:3]), balanced_F1=mean((f[0], mean(f[1:4]), f[4])))
    for name, panel in references.items():
        control = panel[ref]
        stats = accept(control, values)
        out["min_dp_"+name] = stats["min_dp"]
        out["min_df_"+name] = stats["min_df"]
        out["delta_mean_"+name] = out["mean_F1"]-mean(x[2] for x in control.values())
        out["pass_"+name] = stats["precision_gate"] and stats["f1_gate"]
    out["pass_all"] = all(out["pass_"+name] for name in references)
    out["advance_points_only"] = out["pass_all"] and out["delta_mean_selected"] >= .002
    for i, ep in enumerate(ENDPOINTS):
        for field, nums in zip(FIELDS, (p, r, f)):
            out[ep+"_"+field] = nums[i]
    return out


def envelope(data, x, y):
    """Include all ties; strict domination in at least one of two coordinates."""
    highest = float("-inf")
    previous = None
    for a in sorted(data, key=lambda r: (-r[x], -r[y], r["run"], r["experiment"])):
        if a[y] > highest or (a[x], a[y]) == previous:
            highest = a[y]
            previous = a[x], a[y]
            yield a


def analysis(scope, mode, data):
    names = [k+"_precision" for k in ENDPOINTS] + [k+"_recall" for k in ENDPOINTS]
    passes = [z for z in data if z["pass_all"]]
    level = dict(scope=scope, mode=mode, policies=len(data),
                 distinct_pr=len({tuple(t[k] for k in names) for t in data}),
                 point_pass=len(passes), above_gate=sum(t["advance_points_only"] for t in data),
                 max_mean_F1=max(t["mean_F1"] for t in data),
                 max_pass_F1=max((t["mean_F1"] for t in passes), default=None),
                 **{k+"_P_loss":sum(t[k+"_precision"] < t["ref_"+k] for t in data)
                    for k in ENDPOINTS})
    result = []
    for tag, x, y in [("mean_PR", "mean_P", "mean_R"), ("min_P_F1", "min_dp_selected", "mean_F1"),
                      *((ep, ep+"_precision", ep+"_recall") for ep in ENDPOINTS)]:
        # Also retain the original F1 guard in a conditional comparison.
        test = [a for a in data if a["min_df_selected"] >= 0] if tag == "min_P_F1" else data
        current = {}
        for row in envelope(test, x, y):
            key = (row[x], row[y])
            if key not in current:
                current[key] = dict(scope=scope, mode=mode, axis=tag, x=row[x], y=row[y],
                        ties=0, point_pass_ties=0, example_run=row["run"],
                        example_rule=row["experiment"], example_pass=row["pass_all"])
            current[key]["ties"] += 1
            current[key]["point_pass_ties"] += int(row["pass_all"])
        result.extend(current.values())
    return level, result


def run(identifier, last):
    base = baseline_panel()
    frozen = compose(base, CHECKPOINTS["R134-supported"])
    references = dict(canonical=base, historical=load(), selected=frozen)
    grouped = defaultdict(list)
    registry = {r["id"]:r for r in rows(HERE/"EXPERIMENTS.tsv")}
    manifest = []
    for path in sorted(HERE.glob("R*_screen.tsv")):
        label = path.stem.split("_")[0]
        n = int(label[1:4])
        # R231 was still in flight at the R244 audit lock.
        if label in SIMULATION_ONLY or n > last or (identifier == "R244" and label == "R231"):
            continue
        decision = registry[label if label in registry else label[:4]]["decision"]
        if decision == "superseded":
            continue
        scope = "qfo_conditional" if label in PAIR_ONLY else ("pre" if n < 169 else "full")
        records = list(trials(label, base, frozen))
        manifest.append(dict(screen=label, scope=scope, arms=len(records), screen_sha=digest(path),
                             scores_sha=digest(HERE/(label+"_scores.tsv"))))
        for mode, key, values in records:
            entry = point(scope, label, mode, key, values, references)
            for ep, v in frozen["OrthoHMM2-"+mode.title()].items():
                entry["ref_"+ep] = v[0]
            grouped[scope, mode].append(entry)
    counts, front, retained = [], [], []
    for (scope, mode), data in sorted(grouped.items()):
        level, boundary = analysis(scope, mode, data)
        counts.append(level)
        front.extend(boundary)
        winners = {(r["example_run"], r["example_rule"]) for r in boundary}
        retained.extend(row for row in data if (row["run"],row["experiment"]) in winners
                        or row["advance_points_only"])
    if identifier == "R244" and (len(manifest), sum(r["arms"] for r in manifest)) != (77, 6786):
        raise ValueError("Changed R244 audit set")
    for name, data in (("envelopes", front), ("sources", manifest),
                       ("counts", counts), ("examples", retained)):
        table(HERE/f"{identifier}_{name}.tsv", data)
    print(len(manifest), "screens;", sum(r["arms"] for r in manifest), "arm-policies")


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("id")
    p.add_argument("last", type=int)
    args = p.parse_args()
    run(args.id, args.last)
