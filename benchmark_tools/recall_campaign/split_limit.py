"""R911. Upper limits on evidence sharing across a fixed set of split outcomes."""
from itertools import product

import numpy as np

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import check, records


PHY = "OrthoHMM2-Phy"
QFO = ("VGNC", "SwissTrees", "TreeFam-A")
N = {QFO[0]: 1, QFO[1]: 18, QFO[2]: 1}
OTHER = ("OrthoBench", "Three Kingdoms")
CHANNELS = tuple(product((False, True), range(1, 8)))
RATES = ("precision", "recall", "f1")


def channel(code):
    if code & 2:
        return "anchor"
    support = 0
    corroborated = False
    for j in range(3):
        base = 1 << (2 * j + 2)
        if code & (base << 1):
            support |= 1 << j
            if code & base:
                corroborated = True
    return (corroborated, support) if support else ("outside" if code else "miss")


def counts():
    rows = records("R910_masks")
    masks = {int(r["mask"]): int(r["pairs"]) for r in rows}
    if (len(masks) != len(rows) or not masks or min(masks.values()) <= 0
            or not set(masks) <= set(range(1, 256))):
        raise ValueError("Mask census")
    raw = keyed(records("R910_units"), "endpoint", "unit", "mask")
    grid = {}
    for ep, size in N.items():
        cells = np.zeros((256, size, 2), np.int64)
        for m, k in product([0, *masks], range(size)):
            r = raw.pop((ep, str(k), str(m)))
            cells[m, k] = int(r["tp"]), int(r["fp"])
        if np.any(cells < 0) or np.any(cells[0, :, 1]):
            raise ValueError("Impossible count")
        grid[ep] = cells
    if raw:
        raise ValueError("Extra counts")
    mass = np.array([[masks.get(m, 0)] for m in range(256)], np.int64)
    return grid, mass


def categories(cells):
    target = {label: np.zeros_like(cells[0]) for label in ["anchor", "outside", "miss", *CHANNELS]}
    for code in range(256):
        target[channel(code)] += cells[code]
    return target


def selection():
    # Seven nonempty support subsets, with/without matching base support.
    return (np.arange(1 << 14, dtype=np.int64)[:, None] >> np.arange(14)) & 1


def fixed():
    yield "anchor", 0
    for n, paired in product(range(1, 4), (False, True)):
        value = sum(1 << j for j, (confirmed, supporting) in enumerate(CHANNELS)
                    if supporting.bit_count() >= n and (not paired or confirmed))
        yield ("matched_" if paired else "support_") + str(n), value


def grid_counts(db, decisions):
    votes = np.stack([db[k] for k in CHANNELS])
    count = decisions @ votes.reshape(len(CHANNELS), -1)
    return count.reshape((-1, *db["anchor"].shape)) + db["anchor"]


def rates(ep, tpfp, positives):
    """Return rates for each decision, preserving the scorer's arithmetic and rounding."""
    t = np.ascontiguousarray(tpfp[:, :, 0])
    f = tpfp[:, :, 1]
    if np.any(t > positives) or np.any(t < 0) or np.any(f < 0) or np.any(positives <= 0):
        raise ValueError("Invalid endpoint accounting")
    if ep == "VGNC":
        p = np.divide(t, t+f, out=np.zeros_like(t, float), where=t+f != 0)[:, 0]
        r = (t/positives)[:, 0]
    else:
        p = np.round(((t+2)/(t+f+4)).mean(axis=1), 8)
        r = np.round(((t+2)/(positives+4)).mean(axis=1), 8)
    h = np.divide(2*p*r, p+r, out=np.zeros_like(p), where=p+r != 0)
    return np.stack([p, r, h], axis=1)


def endpoint(ep, cells, decisions, mass):
    db = categories(cells)
    positives = cells[:, :, 0].sum(axis=0)
    all_rows = grid_counts(db, decisions)
    # Endpoint-specific oracle additions are labelled positives only, never an estimated production rule.
    ideal = np.repeat(all_rows[-1:], 2, axis=0)
    ideal[:, :, 1] = db["anchor"][:, 1]
    ideal[1, :, 0] += db["outside"][:, 0]
    calls = np.concatenate((all_rows, ideal))
    y = rates(ep, calls, positives)
    ref, = records("R816_scores", policy="observed", stage="full", endpoint=ep)
    for k, number in zip(RATES, y[0]):
        check(number, ref[k], k)
    t, f = db["anchor"].sum(axis=0)
    for k, number in zip(("tp", "fp", "fn"), (t, f, positives.sum() - t)):
        check(number, ref[k], k)
    if np.any(y[-1] < y[-2]) or np.any(y[-2, 2] < y[:-2, 2]):
        raise ValueError("Ceiling violated")
    scores = []
    for name, j in [*fixed(), ("perfect_full", -2), ("perfect_union", -1)]:
        nt, nf = calls[j].sum(axis=0)
        dt, df = int(nt - t), int(nf - f)
        scores.append(dict(endpoint=ep, choice=name, added_calls=int(mass[j]) if j >= 0 else None,
            retained_tp=int(t), retained_fp=int(f), added_tp=dt, added_fp=df, lost_tp=0, removed_fp=0,
            tp=int(nt), fp=int(nf), fn=int(positives.sum() - nt),
            marginal_precision=dt/(dt+df) if dt+df else None,
            **dict(zip(RATES, y[j])), **dict(zip(["delta_" + k for k in RATES], y[j] - y[0]))))
    return y, scores


def population(data):
    r = keyed(records("R493_methods", panel="recovery"), "configuration")
    if len(r) != 10:
        raise ValueError("Incomplete benchmark panel")
    focus = r.pop((PHY,))
    values = np.zeros((len(data), 2), float)
    for j, ep in enumerate(QFO):
        f = data[:, j, 2]
        check(float(f[0]), focus[ep+"_F1"], ep)
        other = np.array([float(s[ep+"_F1"]) for s in r.values()])
        values[:, 0] += f
        values[:, 1] += 1 + (other > f[:, None]).sum(axis=1) + (other == f[:, None]).sum(axis=1)/2
    values[:, 0] += sum(float(focus[ep+"_F1"]) for ep in OTHER)
    values[:, 1] += sum(float(focus[ep+"_rank"]) for ep in OTHER)
    values /= 5
    for j, k in enumerate(("mean_F1", "mean_rank")):
        check(values[0, j], focus[k], k)
    return values, max(float(r["mean_F1"]) for r in r.values())


def summarize(data, values, leader):
    # Collapse duplicate score vectors; all three axes for every endpoint must match.
    _, indices, repeats = np.unique(data[:-2].reshape((len(data)-2, -1)), axis=0,
                                    return_index=True, return_counts=True)
    guards = data[:, :, [0, 2]]
    passing = np.all(guards >= guards[0], axis=(1, 2))
    mean, rank = values.T
    limits, levels = [], []
    for guard in (False, True):
        i = indices[passing[indices]] if guard else indices
        if not len(i):
            raise ValueError("Missing anchor")
        fp, rk = mean[i], rank[i]
        limits.append(dict(guard=int(guard), rules=int(repeats[passing[indices]].sum() if guard else repeats.sum()),
            profiles=len(i), max_mean=fp.max(), min_rank=rk.min(),
            improved=int((fp >= mean[0]+.002).sum()), threshold=int((fp >= .85).sum()),
            match=int((fp >= leader).sum()), rank_target=int((rk <= 3).sum()),
            joint=int(((fp >= .85) & (rk <= 3)).sum())))
    for label, j in [*fixed(), ("perfect_full", -2), ("perfect_union", -1)]:
        levels.append(dict(choice=label, mean_f1=mean[j], delta_mean=mean[j]-mean[0],
                           mean_rank=rank[j], delta_rank=rank[j]-rank[0], passes=int(passing[j])))
    return limits, levels


def run():
    grid, mass = counts()
    decisions = selection()
    pooled = grid_counts(categories(mass), decisions).ravel()
    axes, scores = [], []
    for ep in QFO:
        arr, subset = endpoint(ep, grid[ep], decisions, pooled - pooled[0])
        axes.append(arr)
        scores.extend(subset)
    data = np.stack(axes, axis=1)
    limits, levels = summarize(data, *population(data))
    table(HERE / "R911_endpoints.tsv", scores)
    table(HERE / "R911_limits.tsv", limits)
    table(HERE / "R911_levels.tsv", levels)


if __name__ == "__main__":
    run()
