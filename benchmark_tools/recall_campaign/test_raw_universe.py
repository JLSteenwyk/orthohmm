from io import StringIO

import pytest

import raw_universe as r


def test_different_identities_even_at_fixed_total():
    a = {"A":{(1,2):True,(2,3):False}}
    row, = r.compare("SwissTrees",a,a)
    assert row["positive"]==row["negative"]==1
    with pytest.raises(ValueError,match="set"):
        list(r.compare("SwissTrees",a,{"A":{(1,2):False,(2,3):True}}))


def test_retain_gene_labels_where_alias_changes():
    head = "# Dataset<tab>Protein ID 1<tab>Protein ID 2<tab>Correctness\n"
    data = "NOX\ta\tb\tTP\nHOX\taa\tc\tTN\n"
    mapping = dict(a=1,aa=1,b=2,c=3)
    assert r.official_trees(StringIO(head+data),mapping)=={
        "NOX":{(1,2):True},"HOX":{(1,3):False}}
    with pytest.raises(ValueError):
        r.official_trees(StringIO(head+data+"NOX\taa\tb\tTP\n"),mapping)


def test_positive_vgnc_labels_are_not_false_calls():
    body = "b\ta\tFN\tX\tX\tA\tB\nb\tc\tFP\tX\tY\tA\tB\n"
    ids,labels = dict(a=1,b=2,c=3),{1:"X",2:"X",3:"Y"}
    assert r.official_vgnc(StringIO(body),ids,labels)=={"VGNC":{(1,2):True}}
    with pytest.raises(ValueError):
        r.official_vgnc(StringIO(body),ids,{**labels,3:"X"})
