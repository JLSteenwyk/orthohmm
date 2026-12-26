from types import SimpleNamespace
import pytest
from likelihood_reconcile import compact, distance, encode, reconcile


def test_leaf_concordance():
    a = "((a,b),c,d);"
    assert distance(a, "(d,c,(b,a));") == 0
    assert distance(a, "((a,c),b,d);") == 2
    with pytest.raises(ValueError):
        distance(a, "(a,b,c);")


def test_nonlexical_gene_order():
    r = SimpleNamespace(root_groups=[["B","A"], ["D"]],
                        ortholog_pair_confidence=[("A","B","high"),("A","D","high")])
    roots, pairs = encode(r, ("D","B","A"), [2,5,8], 10)
    assert roots.tolist() == [2,5,5]
    assert pairs.tolist() == [117]
    with pytest.raises(ValueError):
        compact([["A"],["A"]], {"A":1}, [1])
    r.ortholog_pair_confidence.append(("B","A","low"))
    with pytest.raises(ValueError):
        encode(r, ("D","B","A"), [2,5,8], 10)


def test_bypass():
    a, b, rf = reconcile(("Fam", [2,5], ("B","A"), {"A":"x","B":"y"}, "[&R](x,y);", None, 10))
    assert a[0].tolist() == [2,2] and a[1].tolist()==b[1].tolist()
    assert len(a[1]) == 1 and rf == 0
