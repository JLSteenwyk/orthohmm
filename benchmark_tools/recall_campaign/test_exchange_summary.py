from types import SimpleNamespace

import numpy as np
import pytest

import exchange_broad as broad
import exchange_qfo as real
import exchange_summary as summary
from family_exchange import Product, route
from reference import Reference


def example():
    # The SwissTrees label for the same added key can occur in two units.
    sp = np.array([0, 1, 0, 1, 1, 0, 1, 1])
    known = [(0, 1), (2, 3), (2, 4), (5, 6), (5, 7)]
    ref = Reference("SwissTrees", [(j, x, y, y!=4, False)
                   for j in range(2) for x, y in known], sp)
    groups = np.array([1, 1, 3, 3, 3, 6, 6, 6])
    a = Product(groups, groups, np.array([46]))
    b = Product(groups, groups, np.array([1, 19, 20, 46, 47]))
    return SimpleNamespace(n=8, sp=sp, refs=[ref]), a, b


def test_unlabeled_and_counting():
    d, a, b = example()
    result = real.score(d, a, b)
    note = {(r["grain"], r["rule"]):r for r in result["audit"]}
    summary.verify(note)
    assert len(result["units"]) == 12
    item = result["scores"][1]
    assert (item["added_tp"], item["added_fp"], item["added_scored_keys"]) == (4, 2, 3)
    assert item["added_unscored"] == 0
    assert item["marginal_precision"] == 2/3
    first = real.score(d, a, a)["scores"][0]
    summary.balance(item, first, note["candidate", "vacant"])
    with pytest.raises(ValueError):
        summary.balance(dict(item, added_tp=5), first, note["candidate", "vacant"])
    note["candidate", "unique"]["added"] = 7
    with pytest.raises(ValueError):
        summary.verify(note)
    d.refs = [Reference("TreeFam-A", [(0, 5, 6, True, False), (0, 0, 1, True, False)], d.sp)]
    r = real.score(d, a, b)["scores"][1]
    assert r["added_unscored"] == 2


def test_full_history_counts():
    d, a, b = example()
    names = list("abcdefgh")
    owners = {gene:str(code) for gene, code in zip(names, d.sp)}
    positive = {("a", "b"), ("f", "g")}
    ref = (owners, positive, [names[:2], names[2:5], names[5:]])
    initial, prior = broad.decode(a.groups, a.pairs, names)
    old = broad.scorer.statistics(initial, prior, ref)
    for _, _, labels, pairs, note in route(a, b, d.sp):
        groups, calls = broad.decode(labels, pairs, names)
        new = broad.scorer.statistics(groups, calls, ref)
        change = broad.extra(calls, prior, ref, old, new)
        summary.balance({**new, **change}, old, note, True)


def test_original_panel_identity():
    rows = []
    for grain in summary.GRAINS:
        for rule in (*summary.RULES, "optimistic"):
            for r in summary.records("BENCHMARK_SUMMARY", mode=summary.PHY, experiment="R138"):
                if r["benchmark"] in summary.QFO:
                    rows.append(dict(grain=grain, rule=rule, endpoint=r["benchmark"],
                                     **{k:r[k] for k in summary.RATES},
                                     **{"delta_"+k:0 for k in summary.RATES}))
    result = list(summary.benchmark(rows))
    assert len(result) == 8 and sum(r["primary"] for r in result) == 1
    assert all(r["no_loss"] and not r["eligible"] and r["delta_rank"] == 0 for r in result)
    corrupted = dict(rows[0], delta_recall=0.01)
    with pytest.raises(ValueError):
        list(summary.benchmark([corrupted]+rows[1:]))
