import pytest

import dense_pairs as d


def test_anchor_deletes_outside_genes_before_scoring():
    groups = [["a","b","d"],["c"],["e"]]
    owners = dict(a="x",b="y",c="z")
    ref = owners,{("a","b"),("a","c")},[["a","b","c"]]
    result = d.statistics(groups,{("a","b"),("a","d")},ref)
    assert (result["tp"],result["fp"],result["fn"],result["tn"])==(1,0,1,1)
    assert result["groups"]==2 and result["singletons"]==1 and result["coverage"]==2/3
    assert result["calls"]==1 and result["fnr"]==.5 and result["fragmented"]==1
    d.compare(result,dict(result,status="complete"))
    for changes in (dict(status="failed"),dict(pair_digest="x"),dict(f1=1),dict(groups=3)):
        with pytest.raises(ValueError):
            d.compare(result,dict(dict(result,status="complete"),**changes))
    with pytest.raises(ValueError):
        d.statistics(groups,{("b","a")},ref)
    with pytest.raises(ValueError):
        d.statistics(groups+[["c"]],{("a","b")},ref)
