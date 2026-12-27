from itertools import combinations
import pytest
from sim_compare_audit import overlap,structure


def test_disjoint_prediction_pattern():
    pair = list(combinations(range(5),2))
    a,b,c = set(pair[::2]),set(pair[::3]),set(pair[1::2])
    truth = set(pair[2:7])
    r = overlap(truth,a,b,c)
    assert r["true_010"]==0 and r["true_011"]==1 and "false_000" not in r
    assert sum(r.values())==10 and sum(v for k,v in r.items() if k.startswith("true"))==5
    assert overlap(set(pair),set(),set(),set())["true_000"]==10


def test_partition_fragmentation():
    groups = [["a","b"],["c"],["d"]]
    families = [["a","c"],["b"],["d"]]
    sp = dict(a=0,b=1,c=2,d=0)
    stats = structure(groups,families,sp)
    assert stats["merged"]==stats["fragmented"]==1 and stats["singletons"]==2
    extinct = structure(groups,families+[[]],sp)
    assert extinct["empty_founders"]==1 and extinct["fragmented"]==stats["fragmented"]
    with pytest.raises(ValueError):
        structure(groups+[[]],families,sp)
    with pytest.raises(ValueError):
        structure(groups+[["a"]],families,sp)
    with pytest.raises(ValueError):
        structure(groups,families[:-1],sp)
