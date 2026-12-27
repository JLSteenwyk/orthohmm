import numpy as np
import pytest

import branch_rescue
from branch_rescue import observe,co_membership


def test_launcher_passes_a_single_name(monkeypatch):
    calls = []
    monkeypatch.setattr(branch_rescue,"run",calls.append)
    branch_rescue.main(["R788b-all"])
    assert calls==["R788b-all"]


def test_label_outside_both_and_native_only_error():
    default = np.array([1,3])
    deleted = np.array([1,2])
    baseline = np.array([1])
    added = np.array([1,2,7])
    truth = np.array([1,2,4])
    rows = list(observe([default,deleted],truth,baseline,added))
    look = {(r["label"],r["partition"],r["native"]):r["n"] for r in rows}
    assert look["positive",0,0]==look["positive",2,2]==look["positive",3,3]==1
    assert look["negative",0,2]==look["negative",1,0]==1
    assert sum(look.values())==5
    with pytest.raises(ValueError,match="Duplicate"):
        list(observe([default,deleted],truth,np.array([1,1]),added))


def test_same_taxon_and_nonanchor_records_are_excluded(tmp_path):
    p = tmp_path/"test.txt"
    p.write_text("d c b a\n")
    owners = dict(a="x",b="y",c="x")
    order = {g:i for i,g in enumerate(owners)}
    assert list(co_membership(p,order,owners))==[1,5]
    p.write_text("b a\nd b c\n")
    with pytest.raises(ValueError,match="Overlapping"):
        co_membership(p,order,owners)
