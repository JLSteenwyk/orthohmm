"""R695: conditional aggregate stability. VGNC and TreeFam-A stay fixed."""
import numpy as np

from common import HERE
from endpoint_tables import keyed
from matched_frontiers import ENDPOINTS as RESAMPLED, OURS, inputs, ratio, score
from panel import ENDPOINTS, rows
from report import table


ARMS = {"control":"R002", "recovery":"R135"}
METRICS = ("mean_F1", "primary_mean_F1", "dataset_balanced_F1", "mean_rank")
N = 20_000


def summarize(f):
    """Last two axes are endpoints and methods. Competition is within panel."""
    if f.shape[-2] != 5 or not np.isfinite(f).all() or f.min() < 0 or f.max() > 1:
        raise ValueError("Invalid five-endpoint F1")
    better = f[..., :, None] > f[..., None, :]
    equal = f[..., :, None] == f[..., None, :]
    ranks = 1 + better.sum(axis=-2) + (equal.sum(axis=-2)-1)/2
    weak = (equal | better)[..., :3, :, :].all(axis=-3)
    strict = better[..., :3, :, :].any(axis=-3)
    front = ~(weak & strict).any(axis=-2)
    balanced = (f[..., 0, :] + f[..., 1:4, :].mean(axis=-2) + f[..., 4, :])/3
    stats = np.stack([f.mean(axis=-2), f[..., :3, :].mean(axis=-2), balanced,
                      ranks.mean(axis=-2)], axis=-1)
    return stats, front


def draws(seed, n, size):
    rng = np.random.default_rng(seed)
    for start in range(0, size, 500):
        yield rng.multinomial(n, np.full(n, 1/n), size=min(size-start, 500))


def evaluate(e, counts, w, sample):
    # Three and OB are weighted ratios. SwissTrees averages the remaining
    # smoothed per-tree rates after deletions, before reported rounding.
    if e not in RESAMPLED or np.any(sample.sum(axis=1) <= 0):
        raise ValueError("Invalid resampling frame")
    result = score(e, counts, w, sample)
    if e == "SwissTrees":
        den = sample.sum(axis=1)[:, None]
        p, r = [np.round(result[:, :, j]*len(w)/den, 8) for j in range(2)]
        result = ratio(p, r)
    return result[:, :, 2]


def frame(e, data, extra, names):
    reference, w = inputs([r for r in data if r["endpoint"] == e], names)
    old, v = inputs([r for r in extra if r["endpoint"] == e], OURS)
    if not np.array_equal(w, v) or not np.array_equal(
            old[:, :, 0] + old[:, :, 2], reference[:, :2, 0] + reference[:, :2, 2]):
        raise ValueError("Different control families")
    return np.concatenate([reference, old], axis=1), w


def build(names, base, data, extra, size):
    # One resampling index for all twelve observations (eight peers, four
    # OrthoHMM2 arms), never a twelve-way ranking.
    paths = np.broadcast_to(base, (size, *base.shape)).copy()
    removed = {}
    rngs = np.random.SeedSequence(61126).spawn(len(RESAMPLED))
    control = [len(names)+OURS.index(k) if k in OURS else i for i,k in enumerate(names)]
    def panels(arr):
        return np.stack([arr[:, control], arr[:, :len(names)]], axis=1)

    for e, rng in zip(RESAMPLED, rngs, strict=True):
        j = ENDPOINTS.index(e)
        c, w = frame(e, data, extra, names)
        n = len(w)
        chk = panels(evaluate(e, c, w, np.ones((1, n))))[0]
        if not np.allclose(chk, base[:, j, :], rtol=0, atol=1e-11):
            raise ValueError(("Endpoint estimates differ", e))
        paths[:, :, j, :] = panels(np.concatenate([
            evaluate(e, c, w, s) for s in draws(rng, n, size)
        ]))
        leave = np.broadcast_to(base, (n, *base.shape)).copy()
        leave[:, :, j, :] = panels(evaluate(e, c, w, 1-np.eye(n)))
        removed[e] = summarize(leave)[0]
    return paths, removed


def controls(points, totals, names):
    base = np.array([[[float(points[p,k,e]["f1"]) for k in names]
                      for e in ENDPOINTS] for p in ARMS.values()])
    if base.shape != (2, 5, 10) or not set(OURS).issubset(names):
        raise ValueError("Incomplete ten-way comparison")
    for i, k in enumerate(names):
        if k not in OURS and not np.array_equal(base[0, :, i], base[1, :, i]):
            raise ValueError("Changed comparator")
    values, front = summarize(base)
    for a, arm in enumerate(ARMS):
        for i, k in enumerate(names):
            row = totals[arm,k]
            expected = [float(row[m]) for m in METRICS]
            if (not np.allclose(values[a,i], expected, atol=1e-12, rtol=0)
                    or str(front[a,i]) != row["primary_joint_frontier"]):
                raise ValueError("Aggregate or dominance differs")
    return base, values, front


def interval(x):
    lo, mid, hi = np.quantile(x, [.025,.5,.975])
    return dict(low=lo, median=mid, high=hi)


def result(names, observed, front, paths, removed):
    samples, feasible = summarize(paths)
    estimates, changes, influence = [], [], []
    for a, arm in enumerate(ARMS):
        for i, k in enumerate(names):
            v = samples[:, a, i, :]
            stats = dict(panel=arm, configuration=k, draws=len(v),
                         primary_frontier=front[a,i], frontier_fraction=feasible[:,a,i].mean(),
                         f1_and_rank_target=((v[:,0] >= .85) & (v[:,3] <= 3)).mean())
            for j, m in enumerate(METRICS):
                estimates.append(dict(**stats, metric=m, observed=observed[a,i,j],
                                      **interval(v[:,j])))
    for i, k in enumerate(names):
        if k not in OURS:
            continue
        rivals = [(0,i)] + [(1,b) for b,name in enumerate(names) if name not in OURS]
        for a,b in rivals:
            other = "control" if a == 0 else names[b]
            for j, metric in enumerate(METRICS):
                key = dict(configuration=k, other=other, metric=metric,
                           delta=observed[1,i,j]-observed[a,b,j])
                diff = samples[:,1,i,j]-samples[:,a,b,j]
                signed = -diff if metric == "mean_rank" else diff
                changes.append(dict(**key, draws=len(samples), **interval(diff),
                                    better=(signed>0).mean(), tied=(signed==0).mean(),
                                    worse=(signed<0).mean()))
                for e, arr in removed.items():
                    v = arr[:,1,i,j]-arr[:,a,b,j]
                    influence.append(dict(**key, omitted_from=e, families=len(v),
                        low=min(v), high=max(v), max_abs_shift=max(abs(v-key["delta"])),
                        positive=int((v>0).sum()), zero=int((v==0).sum()), negative=int((v<0).sum())))
    return estimates, changes, influence


def run():
    points = keyed(rows(HERE/"R273b_points.tsv"), "panel","method","endpoint")
    totals = keyed(rows(HERE/"R493_methods.tsv"), "panel","configuration")
    names = sorted({k for p,k in totals if p=="recovery"})
    base, observed, front = controls(points, totals, names)
    data, extra = [list(rows(HERE/f"{k}_units.tsv")) for k in ("R668","R694b")]
    if any({r["endpoint"] for r in records} != set(RESAMPLED) for records in (data,extra)):
        raise ValueError("Unexpected resampling endpoint")
    paths, removed = build(names, base, data, extra, N)
    outputs = result(names, observed, front, paths, removed)
    for tag, records in zip(("estimates","changes","deletions"), outputs, strict=True):
        table(HERE/f"R695_{tag}.tsv", records)


if __name__ == "__main__":
    run()
