from collections import Counter
import random
import pytest
import order_panel as s


def test_full_and_sparse_share_basal_daughters():
    for seed in range(1,16):
        t = s.model.tree(24,random.Random(seed))
        small = s.lineages(t,seed)
        assert small==s.lineages(t,seed)
        assert len(set(small))==12
        assert all(set(small)&set(s.model.leaves(c)) for c in t.children)
        assert all(3<=len(g)<=10 for g in s.clades(t))
    with pytest.raises(ValueError):
        s.lineages(s.model.tree(12,random.Random(1)),1)


def test_rotation_preserves_content_and_length():
    assert s.rotate("ABCDEG")=="EGABCD"
    for n in range(3,36):
        v = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghij"[:n]
        assert s.rotate(v)!=v and Counter(s.rotate(v))==Counter(v)
    with pytest.raises(ValueError):
        s.rotate("AB")


def test_loss_above_pruned_daughters_cannot_join_origins():
    truth = {"families":{"1.0":["a","b","c"],"1.1":["d","e"],"2":["f"]},
             "ortholog_pairs":[["a","b"],["a","c"],["d","e"]]}
    r = s.restrict(truth,["one","two"],{"a","c","e"},[])
    assert r["families"]=={"1.0":["a","c"],"1.1":["e"]}
    assert r["ortholog_pairs"]==[("a","c")]
    with pytest.raises(ValueError):
        s.restrict(truth,["one"],{"missing"},[])
