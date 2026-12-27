from types import SimpleNamespace

import pytest

from portable_audit import HERE,match,replay,variability


def test_compact_numeric_and_label_check(tmp_path):
    f = tmp_path/"x.tsv"
    f.write_text("score\tmethod\ttotal\n0.8\tA\t10\n")
    match(f,[dict(score=.8,method="A",total=10)])
    for change in (dict(method="B"),dict(total=9),dict(score=.8001)):
        with pytest.raises(ValueError):
            match(f,[{**dict(score=.8,method="A",total=10),**change}])
    with pytest.raises(ValueError):
        match(f,[])


def test_no_report_skips():
    module = SimpleNamespace(table=None,run=lambda:None)
    with pytest.raises(ValueError,match="Skipped"):
        replay(module,["unknown"])
    module.run = lambda:module.table(HERE/"bogus.tsv",[])
    with pytest.raises(ValueError,match="Unexpected"):
        replay(module,["other"])
    assert module.table is None


def test_variability():
    r = dict(n=3,minimum=.8,maximum=1.5,median=1.,mad=.2)
    variability([1.,1.5,.8],r)
    with pytest.raises(ValueError,match="Bad timing"):
        variability([1.,1.5,.8],dict(r,mad=0))

@pytest.mark.parametrize("field,reason",[("precision","score"),("retained","submission"),
                                         ("pair_sha","products"),("local","submission")])
def test_native_copy(monkeypatch,field,reason):
    import portable_audit as p
    p.official_copy()
    original = p.validation_register.records

    def altered(name,**kw):
        data = original(name,**kw)
        if name=="R805_native":
            data[-1][field] = "0"
        return data

    monkeypatch.setattr(p.validation_register,"records",altered)
    with pytest.raises(ValueError,match=reason):
        p.official_copy()
