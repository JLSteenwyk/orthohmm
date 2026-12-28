from collections import Counter

import pytest

import late_receipts as a


def test_driver_requires_both_name_and_version():
    v = {"tree.py":{"x":{"r1","r3"},"y":{"r2"}},"other.py":{"z":{"r4"}}}
    obs = [("root.script","z"),("root.sub.doc","x")]
    assert a.attribute("tree.py",obs,v)==dict(match="nested",recorded="x",
                                              fields="root.sub.doc",revisions="r1,r3")
    assert a.attribute("tree.py",obs[:1],v)["match"]=="no_digest"
    assert a.attribute("other.py",obs,v)["match"]=="direct"
    assert a.attribute(None,obs,v)["match"]=="no_command"
    assert a.attribute("never.py",obs,v)["match"]=="no_version"
    assert a.attribute("tree.py",obs+[("root.code","x")],v)["match"]=="direct"
    with pytest.raises(ValueError,match="Conflicting"):
        a.attribute("tree.py",obs+[("root.code","y")],v)


def test_compare_inventory(monkeypatch):
    prior = [{"file":"a","blob":"x","latest":True}]
    next_ = [{"file":"a","blob":"x","latest":False},{"file":"a","blob":"y","latest":True}]
    monkeypatch.setattr(a,"rows",lambda t: prior if t.name.startswith("R681b") else next_)
    assert a.earlier("scripts","file blob")==dict(table="scripts",earlier=1,later=2)
    with pytest.raises(ValueError,match="Lost historical"):
        a.earlier("scripts","file latest blob")
    with pytest.raises(ValueError,match="Duplicate"):
        a.earlier("scripts","file")


def test_compare_attempts(monkeypatch):
    row = {"job":str(a.CUTOFF+1),"log_sha256":"x"}
    subset = [{**row,"match":"nested"}]
    monkeypatch.setattr(a,"rows",lambda path: [row] if path.name=="R917_extension.tsv" else subset)
    assert a.reconcile()==Counter(nested=1)
    subset[0]["log_sha256"]="y"
    with pytest.raises(ValueError,match="inconsistent"):
        a.reconcile()
    row["log_sha256"]="y"
    subset.extend(subset)
    with pytest.raises(ValueError,match="inconsistent"):
        a.reconcile()
