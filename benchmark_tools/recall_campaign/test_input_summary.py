import pytest

import input_summary as s


def test_staged():
    s.comparator()
    totals, panel = s.reconstruct()
    s.moving(panel)
    assert len(totals)==6 and len(panel)==118
    assert sum(r["ob4"] for r in panel)==4 and sum(r["ob8"] for r in panel)==8
    assert sum(int(r["proteins"]) for r in panel) == 251378 + 984137 + 443217 + 83404


@pytest.mark.parametrize("table,key,value,call",[
    ("R1022_comparator","fp","0","comparator"),
    ("R1022_files","sha256","different","reconstruct"),
    ("R1023_inputs","bytes","3","reconstruct"),
    ("R1023_inputs","proteins","1","reconstruct"),
    ("R696_products","input_sha","changed","reconstruct"),
    ("R1024_provider","same_fasta","True","moving"),
])
def test_reject_changes(table,key,value,call,monkeypatch):
    read = s.records

    def changed(name, **kw):
        out = read(name,**kw)
        if name == table:
            out[0][key] = value
        return out

    monkeypatch.setattr(s,"records",changed)
    with pytest.raises(ValueError):
        if call=="moving":
            s.moving(s.reconstruct()[1])
        else:
            getattr(s,call)()
