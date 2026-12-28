from copy import deepcopy

import pytest

import yeast_masks as y


def fixture():
    # Gene m is unlabelled. e repeats a development sequence. Only C has a screen hit.
    pillars = {"A":["a","b"],"B":["c","d"],"C":["e","f","g"]}
    a = {"x":["a","c"],"y":["b","d"],"z":["e","f","g"],"n":["m"]}
    b = {"x":["a","b","c"],"y":["d","e"],"z":["f","g","m"]}
    groups = {(mode,arm):g for mode in y.MODES for arm,g in zip(y.ARMS,(a,b,b))}
    return groups,set("abcdefgm"),pillars,{"e","m"},{"C"}


def test_one_excluded_gene_is_not_one_excluded_pillar():
    _,_,labels,e,_ = fixture()
    no_gene = dict(y.labels(labels,e,"drop_gene"))
    assert no_gene["C"]==["f","g"]
    assert dict(y.labels(labels,e,"drop_pillar"))=={"A":["a","b"],"B":["c","d"]}
    assert dict(y.labels(labels,e,"full"))==labels
    assert dict(y.labels(labels,{"a","b","c"},"drop_gene"))=={"B":["d"],"C":["e","f","g"]}
    with pytest.raises(ValueError):
        list(y.labels(labels,e,"bad"))


def test_retained_calls_are_partition_intersection():
    raw,_,_,_,_ = fixture()
    a,b = raw["seq","control"],raw["seq","recovery"]
    common = y.common_groups(a,b)
    assert {tuple(sorted(g)) for g in common.values()}=={("a","c"),("b",),("d",),("e",),("f","g"),("m",)}
    assert len(y.membership(common))==8
    with pytest.raises(ValueError):
        y.common_groups({**a,"another":["w"]},b)


def test_screen_uses_endpoint_errors_while_exclusions_remove_whole_pairs():
    profiles,units = y.sufficient(*fixture())
    scores,changes = y.summarize(profiles,units)
    assert len(scores)==30 and len(changes)==10
    v = {r["scope"]:r for r in scores if r["arm"]=="recovery" and r["mode"]=="phy"}
    assert [(v[k]["tp"],v[k]["fp"],v[k]["fn"]) for k in (*y.SCOPES,*y.SPLIT)]==[
        (2,3,3),(2,2,1),(1,2,1),(1,0.5,2),(1,2.5,1)]
    a, = [r for r in changes if r["mode"]=="seq" and r["scope"]=="full"]
    assert (a["retained_tp"],a["retained_fp"],a["added_tp"],a["added_fp"],
            a["lost_tp"],a["removed_fp"],a["neither"])==(1,1,1,2,2,1,1)
    assert a["marginal_precision"]==pytest.approx(1/3)


def test_duplicate_hit_and_score_errors():
    raw,genes,pillars,exact,positive = fixture()
    actual = raw["seq","recovery"]
    units = y.score_groups(actual,pillars,genes)["records"]
    y.compare_rows(actual,pillars,units)
    for k,v in (("tp",17),("fn",2),("fp",1.5),("genes",4)):
        modified = deepcopy(units)
        modified[0][k] = v
        with pytest.raises(ValueError):
            y.compare_rows(actual,pillars,modified)
    with pytest.raises(ValueError):
        y.sufficient(raw,genes,pillars,exact|{"x"},positive)
    with pytest.raises(ValueError):
        y.sufficient(raw,genes,pillars,exact,positive|{"missing"})
