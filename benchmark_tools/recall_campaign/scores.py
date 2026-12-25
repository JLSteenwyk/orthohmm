"""Score group and cross-species endpoints and report marginal changes in eligible calls."""
from collections import Counter

import numpy as np

from panel import prf


def flatten(ref, counts):
    # Match the native order of operations; SwissTrees is a macro mean
    # of the two axes, not a mean of family F1 scores.
    tp, fp, fn = counts.T
    if ref.macro:
        p, r = ((tp + 2.) / (tp + fp + 4.)).mean(), ((tp + 2.) / (tp + fn + 4.)).mean()
        return prf(float(round(p, 8)), float(round(r, 8)))
    if ref.name == "OrthoBench":
        tp, fp, fn = [sum(int(x) / (len(ref.groups[i]) - 1) for i, x in enumerate(column))
                      for column in counts.T]
        return tuple(x * 100 / 100 for x in prf(tp/(tp + fp) if tp+fp else 0, tp/(tp + fn)))
    tp, fp, fn = (int(x) for x in counts.sum(axis=0))
    p, r = tp/(tp + fp) if tp+fp else 0, tp/(tp + fn)
    if ref.name == "Three Kingdoms":
        return p, r, 2*tp/(2*tp + fp + fn)
    return prf(p, r)


class Outcome:
    def __init__(self, ref, groups=None, pairs=None, *, pred=None, fp=None):
        self.ref = ref
        if pred is None:
            pred = ref.prediction(groups, pairs)
        if fp is None:
            fp = ref.false_positives(pred, groups, pairs)
        self.pred, self.fp = pred, fp
        self.tp = self.pred & ref.positive
        self.counts = self.components(self.tp, self.fp, ref.positive & ~pred)
        self.score = flatten(ref, self.counts)
        self.summary = dict(zip(("precision", "recall", "f1"), self.score))
        self.summary.update(tp=int(self.tp.sum()), fp=len(self.fp), fn=int(ref.positive.sum()-self.tp.sum()))
        if ref.macro:
            negatives = int((~ref.positive).sum())
            self.summary["tn"] = negatives - len(self.fp)
            self.summary["fpr"] = len(self.fp) / negatives if negatives else None
        self.summary["fnr_raw"] = self.summary["fn"] / int(ref.positive.sum())

    def components(self, tp, fp, fn):
        ref = self.ref
        if ref.name == "VGNC":
            return np.array([[tp.sum(), len(fp), fn.sum()]])
        negatives = np.zeros(len(ref.families))
        if ref.macro:
            negatives = np.bincount(ref.fi[list(fp)], minlength=len(negatives))
        elif ref.name == "Three Kingdoms":
            for a, b in fp:
                negatives[ref.owner[a]] += .5
                negatives[ref.owner[b]] += .5
        else:
            for k, v in Counter(i for i, _, _ in fp).items():
                negatives[k] = v
        return np.stack([ref.counts(tp), negatives, ref.counts(fn)], axis=1)

    def change(self, before):
        if before.ref is not self.ref:
            raise ValueError("Mismatched references")
        added = self.tp & ~before.tp
        extra = self.fp - before.fp
        lost = before.tp & ~self.tp
        d = self.components(added, extra, lost)
        tp, fp, fn = (d*self.ref.weights[:, None]).sum(axis=0) if self.ref.name == "OrthoBench" else d.sum(axis=0)
        return dict(retained_tp=int((self.tp & before.tp).sum()), retained_fp=len(self.fp & before.fp),
                    added_tp=int(added.sum()), added_fp=len(extra), lost_tp=int(lost.sum()),
                    removed_fp=len(before.fp - self.fp),
                    marginal_precision=float(tp/(tp + fp)) if tp + fp else None,
                    delta_precision=self.score[0]-before.score[0], delta_recall=self.score[1]-before.score[1],
                    delta_f1=self.score[2]-before.score[2])


def group_stats(groups, sp):
    counts = np.bincount(groups)
    within = np.unique(groups.astype(np.int64) * (sp.max()+1) + sp, return_counts=True)[1]
    total = int((counts * (counts-1)).sum() // 2)
    cross = total - int((within * (within-1)).sum() // 2)
    lo, hi = np.full(len(counts), sp.max(), np.int32), np.zeros(len(counts), np.int32)
    np.minimum.at(lo, groups, sp)
    np.maximum.at(hi, groups, sp)
    return dict(groups=int((counts > 0).sum()), singletons=int((counts == 1).sum()),
                largest=int(counts.max()), size_p95=float(np.quantile(counts[counts>0], .95)),
                all_pairs=total, cross_pairs=cross, cross_coverage=float(counts[lo != hi].sum() / len(sp)))


def fragmentation(ref, groups):
    if not ref.groups:
        return {}
    pieces = [len(set(groups[list(genes)])) for genes in ref.groups.values()]
    return dict(fragmented=sum(x > 1 for x in pieces), pieces=sum(pieces),
                ref_groups=len(pieces), max_pieces=max(pieces))


def paired(ref, before, after, *, reps=20000, seed=61125):
    if ref.name in ("VGNC", "TreeFam-A"):
        return None
    n = len(before.counts)
    rng = np.random.default_rng(seed)

    def resample(counts, weights):
        t, f, m = counts.T
        if ref.macro:
            p, r = (weights @ ((t+2)/(t+f+4))) / n, (weights @ ((t+2)/(t+m+4))) / n
        else:
            t, f, m = (weights @ (counts * ref.weights[:, None])).T
            p = np.divide(t, t+f, out=np.zeros_like(t), where=t+f > 0)
            r = t / (t+m)
        return np.stack([p, r, np.divide(2*p*r, p+r, out=np.zeros_like(p), where=p+r > 0)], axis=1)

    values = []
    for start in range(0, reps, 500):
        w = rng.multinomial(n, np.full(n, 1/n), size=min(reps-start, 500))
        values.append(resample(after.counts, w) - resample(before.counts, w))
    return np.quantile(np.concatenate(values), [.025, .975], axis=0).tolist()
