from types import SimpleNamespace as Obj

import numpy as np
import pytest

import copy_responses as r


def example():
    d = Obj(n=5, ids=dict(zip("abcde",range(5))), sp=np.array([0,1,0,2,3]))
    group = np.array([0,0,1,2,2])
    final = np.array([0,0,1,0,0])
    data = [dict(source_family=f"Family{j:07d}", genes=genes, evidence="hmm_complement",
                 recovery_family="Recovery0000000") for j, genes in ((0,"a,b"),(2,"d,e"))]
    return d,group,final,data


def test_cross_evidence_reconstructs_complete_pairs():
    extra, counts, sources = r.recover(*example())
    assert counts == {"hmm_complement":1}
    assert sources==2
    np.testing.assert_array_equal(extra, [3,4,8,9])


@pytest.mark.parametrize("genes", ["a", "a,a", "a,c", "a,b,b"])
def test_no_partial_or_wrong_source(genes):
    args = example()
    args[3][0]["genes"] = genes
    with pytest.raises(ValueError,match="intact"):
        r.recover(*args)


def test_no_overlapping_species_or_unjoined_members():
    args = example()
    args[0].sp[4]=1
    with pytest.raises(ValueError,match="taxon"):
        r.recover(*args)
    args = example()
    args[2][4]=2
    with pytest.raises(ValueError,match="attachment"):
        r.recover(*args)


def test_root_effect_is_not_the_addition():
    d,g,f,data = example()
    extra = r.recover(d,g,f,data)[0]
    base = np.array([1,19])
    full = np.r_[extra,19]
    cells = r.stages(base,full,g,extra)
    np.testing.assert_array_equal(cells["root"], [19])
    np.testing.assert_array_equal(cells["join"], [1,3,4,8,9,19])
    assert len({r.signature(v) for v in cells.values()}) == 4
    with pytest.raises(ValueError,match="cross-family"):
        r.stages(base,full,g,extra[1:])
    with pytest.raises(ValueError,match="unsorted"):
        r.signature(np.r_[base,extra])


def test_verify_projection_including_confidence(monkeypatch):
    d,candidates,*_ = example()
    detail = [dict(gene_a="a",gene_b="b",confidence="high"),
              dict(gene_a="a",gene_b="d",confidence="medium")]
    monkeypatch.setattr(r,"rows",lambda path:detail)
    proof = dict(before_joins="1",within=r.runner.pair_hash([("a","b","high")])[1],additions="1")
    r.verify_confidence(d,candidates,None,proof)
    detail[0]["confidence"]="medium"
    with pytest.raises(ValueError,match="changed calls"):
        r.verify_confidence(d,candidates,None,proof)
    detail[1]["confidence"]="high"
    with pytest.raises(ValueError,match="Unexpected confidence"):
        r.verify_confidence(d,candidates,None,proof)
