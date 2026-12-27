import pytest
import copy_design as cd


def test_fixed_counterparts():
    rows = cd.design()
    assert len(rows) == len({r["refined"] for r in rows}) == 4
    assert len({r["control"] for r in rows}) == 1
    assert len({r["marker_sha"] for r in rows}) == 2
    assert [r["parent"] for r in rows] == ["R661", "R797", "R798", "R799"]


def test_no_missing_arm(monkeypatch):
    orig = cd.records
    def records(name, **kw):
        data = orig(name, **kw)
        if name == "R795_plans" and kw.get("policy") == "no_large":
            return []
        return data
    monkeypatch.setattr(cd, "records", records)
    with pytest.raises(ValueError):
        cd.design()


def test_roots_change_pairs_without_changing_join_yield():
    counts = cd.reference()
    assert len({h for n,h in counts.values()}) == 4
    assert counts["root"][0]-counts["base"][0] == -85476
    assert counts["join"][0]-counts["base"][0] == 985400


def test_missing_root_control(monkeypatch):
    original = cd.records
    monkeypatch.setattr(cd,"records",lambda *a,**k: [row for row in original(*a,**k) if row.get("mask")!="8"])
    with pytest.raises(ValueError):
        cd.reference()
