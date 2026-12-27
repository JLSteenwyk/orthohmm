from fractions import Fraction

import numpy as np
import pytest

from reference_influence import analysis, family_f1, OH, OF
import portable_audit


@pytest.mark.parametrize("file,field", [("examples","added_genes"),("events","between"),
                                        ("roster","uncertain")])
def test_examples_are_not_interchangeable(monkeypatch,file,field):
    portable_audit.examples()
    original = portable_audit.rows

    def replace(path):
        data = list(original(path))
        if path.name=="R732_"+file+".tsv":
            next(r for r in data if r["label"]=="RefOG049")[field]="17"
        return data

    monkeypatch.setattr(portable_audit,"rows",replace)
    with pytest.raises(ValueError):
        portable_audit.examples()


def test_exact_per_family_ties():
    assert family_f1([3,3,0])==family_f1([1,0,1])==Fraction(2,3)
    assert family_f1([0,9,4])==0
    with pytest.raises(ValueError):
        family_f1([.5,1,1])
    with pytest.raises(ValueError):
        family_f1([0,10,0])


def test_omission_renormalizes_and_keeps_three_configurations():
    names = ["OrthoHMM2-Seq",OH,OF]
    counts = np.array([[[0,4,6],[6,0,0],[3,0,3],[0,4,6],[3,0,3]],
                       [[0,1,3],[2,0,1],[3,0,0],[0,1,3],[1,0,2]]])
    a,b,c,d = list(analysis(names,counts,np.array([1/3,.5]),["x","y"]))
    assert a["winner"]=="tie" and c["winner"]=="oh"
    assert b["winner"]==d["winner"]=="of"
    assert c["rank_omit"]==2 and c["top_omit"]==OF and c["omit"]==pytest.approx(.8)
    assert d["rank_omit"]==1 and d["top_omit"]==OH and d["omit"]==1
    assert c["full"]==d["full"]==pytest.approx(6/6.5)
    with pytest.raises(ValueError):
        list(analysis(names,counts,np.ones(2),["x","x"]))
