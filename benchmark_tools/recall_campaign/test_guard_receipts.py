from copy import deepcopy

import pytest

import guard_receipts as g


def test_real_contract():
    records = g.records("R959_contract")
    assert g.contract(records)=={"agree":468,"conflict":432}
    records[0]["proof"] = "6"*64
    with pytest.raises(ValueError):
        g.contract(records)


def test_release_only_two_files_and_optional_binary():
    def package(x):
        return dict(dirty=False,status="frozen",leiden="a",python="b",script="c",driver="d",app=x,
                    files={**{k:x*64 for k in g.MODIFIED},g.CUDA:x*64,"ordinary.py":"a"*64},
                    sources={"orthohmm/"+k:x*64 for k in g.MODIFIED})
    first,second = package("a"),package("b")
    proof = [dict(file=k,tested="c"*64 if k==g.CUDA else v,released=v,app=second["app"],
                  exercised_cpu=int(k!=g.CUDA),rank_check=int(k in g.MODIFIED))
             for k,v in second["files"].items()]
    assert g.build(first,second,proof)==3
    with pytest.raises(ValueError,match="outside"):
        g.build(second,second,proof)
    proof[0]["tested"] = "b"
    with pytest.raises(ValueError,match="discrepancy"):
        g.build(first,second,proof)


def paired():
    prior = g.keyed(g.records("R179_records"),"run")
    source = g.digest(g.HERE/"R138_frozen.json")
    release = "a"*64
    rows = []
    for k in ("R179A02-ob4-seq","R179A03-ob4-phy"):
        row = deepcopy(prior[k,])
        row.update(run="R962-ob4-"+row["mode"],prior=k,prior_receipt=row["receipt"],
                   receipt="b"*64,samples="c"*64,freeze=release,job="new")
        rows.append(row)
    return rows,prior,source,release,"new"


def test_baseline_pair():
    assert [r["phy"] for r in g.products(*paired())]==[0,7]


@pytest.mark.parametrize("key",[*g.PHY,*g.COMMON,"freeze","groups","prior","recovery","job","samples"])
def test_reject_changed_product(key):
    args = paired()
    args[0][1][key] = "0"
    with pytest.raises(ValueError):
        g.products(*args)
