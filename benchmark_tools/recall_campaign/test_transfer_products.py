import pytest

import transfer_products as t


def test_only_product_changes():
    src = t.records("R719_contrasts")
    out = t.publication_rows()
    changes = [(a["study"], a["mode"], k, a[k], b[k])
               for a,b in zip(src,out, strict=True) for k in a if a[k] != b[k]]
    assert changes == [("YGOB","phy","product","native","membership")]
    for r in out:
        if r["tier"] == "transfer":
            assert (r["product"] == "membership") == (r["mode"] == "seq" or r["study"] == "YGOB")


@pytest.mark.parametrize("source,field", [
    ("R827_scores","parser"), ("R662_cells","unit"), ("R827_scores","groups"),
    ("R158_scores","fp"), ("R719_contrasts","product"), ("R719_contrasts","f1_control"),
])
def test_evidence_must_match(monkeypatch,source,field):
    records = t.records

    def changed(name,**filters):
        rows = records(name, **filters)
        if name == source:
            i = next(i for i,x in enumerate(rows) if name != "R719_contrasts" or x["study"] == "YGOB")
            rows[i][field] = "0"
        return rows

    monkeypatch.setattr(t, "records", changed)
    with pytest.raises(ValueError):
        t.publication_rows()
