import pytest
import package_coverage as p


@pytest.mark.parametrize("run,freeze",[("R163","R138"),("R539","R540")])
def test_cumulative_source_audit(run,freeze):
    first, second, third = p.verify(run,freeze)
    assert second["fraction"] >= .85
    assert third["covered"]==first["covered"]+second["added_lines"]+third["added_lines"]
    assert second["evidence_covered"] < third["evidence_covered"]
    assert third["recovery_fraction"] > .95


@pytest.mark.parametrize("key,value",[("covered","62"),("sha256","f"*64),("statements","62")])
def test_reject_non_matching_file(key,value,monkeypatch):
    load = p.records
    def altered(name):
        rows = load(name)
        if name=="R539_coverage":
            r, = [x for x in rows if x["scope"]=="unit_integration" and x["file"]=="compact_recovery.py"]
            r[key]=value
        return rows
    monkeypatch.setattr(p,"records",altered)
    with pytest.raises(ValueError):
        p.verify("R539","R540")
