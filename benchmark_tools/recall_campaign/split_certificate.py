"""R912. Independent scalar check of add-only scope, duplicate scores and ranks."""
from collections import Counter
from itertools import combinations
from statistics import fmean

from common import HERE
from report import table
from validation_register import check, records

ENDPOINTS = ["VGNC", "SwissTrees", "TreeFam-A"]
POLICIES = ["no_medium", "no_large", "neither"]


def nonempty(values):
    for n in range(1, len(values)+1):
        yield from combinations(values, n)


def support(present):
    if ("observed", "full") in present:
        return "existing"
    votes = tuple(p for p in POLICIES if (p, "full") in present)
    if not votes:
        return "others" if present else "absent"
    return votes, any((p, "base") in present for p in votes)


def census():
    bits = {int(r["bit"]): (r["policy"], r["stage"]) for r in records("R909_design")}
    if sorted(bits) != [2**j for j in range(8)]:
        raise ValueError("Incomplete mask")
    def label(value):
        k = int(value)
        return support([state for b, state in bits.items() if k & b])
    cells, mass, total = Counter(), Counter(), Counter()
    for r in records("R910_units"):
        group = label(r["mask"])
        unit = (r["endpoint"], int(r["unit"]))
        for key in ("tp", "fp"):
            cells[group, unit, key] += int(r[key])
        total[unit] += int(r["tp"])
    for r in records("R910_masks"):
        mass[label(r["mask"])] += int(r["pairs"])
    return cells, mass, total


def metrics(ep, counts):
    if ep == "VGNC":
        (t, f, n), = counts
        p, r = t/(t + f) if t+f else 0., t/n
    else:
        p = round(fmean((t+2)/(t+f+4) for t, f, n in counts), 8)
        r = round(fmean((t+2)/(n+4) for t, f, n in counts), 8)
    return p, r, 2*p*r/(p+r) if p+r else 0.


def scores(classes, cells, totals, perfect=False):
    axes, counts = [], []
    for endpoint, n in zip(ENDPOINTS, (1, 18, 1)):
        output = []
        for unit in range(n):
            key = (endpoint, unit)
            tp = cells["existing", key, "tp"] + sum(cells[k, key, "tp"] for k in classes)
            fp = cells["existing", key, "fp"]
            if not perfect:
                fp += sum(cells[k, key, "fp"] for k in classes)
            output.append((tp, fp, totals[key]))
        axes.append(metrics(endpoint, output))
        counts.append(tuple(map(sum, zip(*output))))
    return tuple(axes), counts


def panel():
    methods = records("R493_methods", panel="recovery")
    by = {r["configuration"]: r for r in methods}
    a = by.pop("OrthoHMM2-Phy")
    rivals = [[float(r[ep + "_F1"]) for r in by.values()] for ep in ENDPOINTS]
    held = ("OrthoBench", "Three Kingdoms")
    constants = tuple(sum(float(a[h + suffix]) for h in held) for suffix in ("_F1", "_rank"))
    def compare(x):
        f1, rank = constants
        for (_, _, z), fixed in zip(x, rivals):
            f1 += z
            rank += 1 + sum(.5 if v == z else 1 if v > z else 0 for v in fixed)
        return f1 / 5, rank / 5
    return compare, max(float(v["mean_F1"]) for v in by.values())


def passed(value, initial):
    return all(a >= b and y >= z for (a, _, y), (b, _, z) in zip(value, initial))


def checked(reported, new):
    for k, v in new.items():
        if v is None:
            if reported[k] != "NA":
                raise ValueError((k, reported[k]))
        else:
            check(reported[k], v, k)


def limits(counts, compare, leader, initial):
    base = compare(initial)[0]
    for guard in (0, 1):
        keep = {x: compare(x) for x in counts if not guard or passed(x, initial)}
        f, rank = zip(*keep.values())
        yield dict(guard=guard, profiles=len(keep), rules=sum(counts[x] for x in keep),
                   max_mean=max(f), min_rank=min(rank), improved=sum(v >= base+.002 for v in f),
                   threshold=sum(v >= .85 for v in f), match=sum(v >= leader for v in f),
                   rank_target=sum(q <= 3 for q in rank),
                   joint=sum(v >= .85 and q <= 3 for v, q in keep.values()))


def fixed(keys):
    yield "anchor", (), False
    for each in range(1, 4):
        choices = [key for key in keys if len(key[0]) >= each]
        yield "support_"+str(each), choices, False
        yield "matched_"+str(each), [key for key in choices if key[1]], False
    yield "perfect_full", keys, True
    yield "perfect_union", [*keys, "others"], True


def run():
    cells, mass, totals = census()
    keys = [(group, b) for group in nonempty(POLICIES) for b in (True, False)]
    compare, leader = panel()
    anchor, raw = scores((), cells, totals)
    base, rank = compare(anchor)
    counts = Counter({anchor: 1})
    for active in nonempty(keys):
        counts[scores(active, cells, totals)[0]] += 1
    if sum(counts.values()) != 16384:
        raise ValueError("Incomplete enumeration")
    validations = []
    for result in limits(counts, compare, leader, anchor):
        r, = records("R911_limits", guard=str(result["guard"]))
        checked(r, result)
        validations.append(dict(check="limit_" + r["guard"], values=len(result), verified=True))
    for name, active, ideal in fixed(keys):
        point, numbers = scores(active, cells, totals, ideal)
        mean, place = compare(point)
        metrics_ = dict(mean_f1=mean, delta_mean=mean-base, mean_rank=place,
                        delta_rank=place-rank, passes=int(passed(point, anchor)))
        r, = records("R911_levels", choice=name)
        checked(r, metrics_)
        n = len(metrics_)
        for j, ep in enumerate(ENDPOINTS):
            t, f, total = numbers[j]
            t0, f0, _ = raw[j]
            count = (t-t0) + (f-f0)
            values = dict(added_calls=None if ideal else sum(mass[k] for k in active),
                          retained_tp=t0, retained_fp=f0, added_tp=t-t0, added_fp=f-f0,
                          lost_tp=0, removed_fp=0, tp=t, fp=f, fn=total-t,
                          marginal_precision=(t-t0)/count if count else None)
            for label, v, a in zip(("precision", "recall", "f1"), point[j], anchor[j]):
                values[label], values["delta_"+label] = v, v-a
            r, = records("R911_endpoints", endpoint=ep, choice=name)
            checked(r, values)
            n += len(values)
        validations.append(dict(check=name, values=n, verified=True))
    table(HERE / "R912_checks.tsv", validations)
