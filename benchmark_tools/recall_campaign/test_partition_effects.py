import pytest

from partition_effects import design, group, offered, path, reconcile, unpack


def cell(**kw):
    row = dict(unit=0, of=1, n=2, native=32, refined=0, candidates=2, donor=3, reason="transient_cluster")
    return unpack(dict(row, **kw))


def test_r789_order_differs_from_r910():
    bits = design()
    r = cell()
    assert r["cohort"] == "of_only"
    assert tuple(group(r)) == ("earlier_partition", "total", "transient_cluster")
    for policy in ("observed", "no_medium", "neither"):
        result = path(r, policy, bits)
        assert not result["full"] and not result["candidates"]
    assert path(r, "no_large", bits)["inside"]
    assert path(cell(candidates=4), "no_large", bits)["outside"]
    assert path(cell(native=0), "no_large", bits)["unresolved"]


@pytest.mark.parametrize("kw", [dict(native=2), dict(native=1), dict(donor=5), dict(of=2),
                                dict(n=0), dict(candidates=16), dict(native=256), dict(refined=-1)])
def test_invalid_input(kw):
    with pytest.raises(ValueError, match="incidence"):
        cell(**kw)


def test_overlapping_eligibility_retains_mass():
    data = list(offered("SwissTrees", [cell(), cell(unit=1, donor=7, n=1)], {0: .02, 1: .01}))
    row, = (r for r in data if r["scope"] == "total" and r["cohort"] == "of_only")
    assert (row["raw"], row["slots"], row["vacant"]) == (3, 3, 1)
    assert row["raw_mass"] == pytest.approx(.05)
    assert row["vacant_mass"] == .01


def test_cost_balance_includes_lost_positives_and_removed_errors():
    before = dict(tp=5, fp=2, precision=5/7, recall=.5, f1=10/17)
    after = dict(tp=6, fp=2, precision=6/8, recall=.6, f1=12/18)
    args = ["VGNC", before, after, "no_large", "full", 2, 1, 1]
    out = reconcile(*args, 1, .2, .1)
    assert out["added_tp"] == 2 and out["lost_tp"] == 1
    with pytest.raises(ValueError):
        reconcile(*args, 0, .2, .1)
    with pytest.raises(ValueError):
        reconcile(*args, 1, .2, .0)
