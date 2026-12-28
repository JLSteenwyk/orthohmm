from itertools import product

import numpy as np
import pytest

import median_effects as m
import median_trials as run
from panel import prf


def test_membership_is_not_native_pair_recovery():
    genes = np.array([1, 1, 1, 2])
    initial = dict(groups=np.array([0, 0, 1, 1]), keys=np.array([1, 11]))
    sp = np.arange(4)
    groups = run.membership(genes, None, initial, sp)
    native = run.membership(genes, np.array([1]), initial, sp)
    assert (groups["calls_added"], groups["calls_lost"]) == (2, 1)
    assert (native["calls_added"], native["calls_lost"]) == (0, 1)
    assert groups["members_added"] == native["members_added"] == 2
    with pytest.raises(ValueError, match="outside"):
        run.membership(genes, np.array([11]), initial, sp)


@pytest.mark.parametrize("mode", ("seq", "phy"))
def test_sham_and_unrounded_loss(mode):
    key = "OrthoHMM2-"+mode.capitalize()
    original = m.anchor("R138")[key]
    arms = dict.fromkeys(m.RULES, original)
    assert not any(row["thresholds"] for row in m.panel(key, arms))
    perfect = dict.fromkeys(original, (1., 1., 1.))
    arms.update(inclusive=perfect, all=perfect)
    rows = list(m.panel(key, arms))
    assert [r["rule"] for r in rows if r["primary_pass"]] == ["inclusive"]
    perfect["TreeFam-A"] = prf(np.nextafter(original["TreeFam-A"][0], 0.), 1.)
    assert not any(row["thresholds"] for row in m.panel(key, arms))
    arms.pop("interior")
    with pytest.raises(ValueError):
        list(m.panel(key, arms))


def test_work_by_size_and_cutoff(monkeypatch):
    datasets = ("ob", "three", "qfo")
    profiles = [dict(dataset=d, size=5, missing=4, inside=1, tied=3, slots=2, families=3)
                for d in datasets]
    entry = dict(zip(m.RULES, ((9, 0, 0), (12, 3, 0), (3, 0, 6), (9, 3, 3), (15, 6, 0))))
    searches = []
    for d, name in product(datasets, m.RULES):
        q, add, lost = entry[name]
        searches.append(dict(dataset=d, rule=name, queries=q, requests=q*4, added=add,
                             dropped=lost, requested_residues=q*4*5, novel=q))
    scores = [dict(dataset=d, queries=3, requests=12, tested=11, accepted=5, novel=3, common=2)
              for d in datasets]
    tables = dict(R964_profiles=profiles, R964_work=searches, R965_evidence=scores)
    monkeypatch.setattr(m, "records", tables.__getitem__)
    by, outcomes = m.verify_work()
    assert len(by) == len(outcomes) == 15
    assert all(r["fraction"] == 1 for r in outcomes)
    searches[3]["added"] = 1
    with pytest.raises(ValueError, match="Unaccounted"):
        m.verify_work()


def test_unchanged_histories_have_zero_contrasts(monkeypatch):
    monkeypatch.setattr(m, "N", 50)
    data = np.array([[3, 2, 0], [1, 1, 1]])
    rules = dict.fromkeys(m.RULES, {"SwissTrees": (0.5, 0.5, 0.5)})
    rows = list(m.paired("SwissTrees", np.ones(2), [data]*5, rules, "seq"))
    assert len(rows) == 15
    assert all(x["low"] == x["high"] == x["mean"] == 0 for x in rows)
