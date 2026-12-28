from copy import deepcopy

import pytest

import yeast_pair_types as y


def study():
    labels = {"one":["a"],"two":["b","c"],"three":["d","e","f"],"four":["g"]}
    control = {"i":["a","c","d","e"],"j":["f","g","m"],"k":["b"]}
    new = {"p":["b","c","a","g","m"],"q":["d","e","f"]}
    return control,new,labels,{"one","two"}


def test_crossing_counted_once():
    c,n,t,s = study()
    raw = list(y.classify(c,n,t,s))
    assert len(raw)==10
    data = {(r["first"],r["second"]):r for r in raw}
    assert data["positive_many","positive_one"]["retained_fp"]==1
    assert data["positive_many","positive_one"]["added_fp"]==1
    assert data["positive_many","negative_many"]["removed_fp"]==2
    assert data["positive_one","negative_many"]["removed_fp"]==2
    assert data["negative_many","negative_one"]["removed_fp"]==1
    assert data["positive_one","negative_one"]["added_fp"]==1
    assert data["positive_many","negative_one"]["added_fp"]==2
    assert data["negative_many","negative_many"]["retained_tp"]==1
    assert data["negative_many","negative_many"]["added_tp"]==2
    assert data["positive_many","positive_many"]["added_tp"]==1
    assert [sum(r[k] for r in raw) for k in
            ("added_tp","added_fp","lost_tp","removed_fp","retained_tp","retained_fp")]==[3,4,0,5,1,1]


def test_only_retained_reference_members():
    c,n,t,s = study()
    t.pop("two")
    raw = list(y.classify(c,n,t,s))
    assert sum(r["added_fp"] for r in raw)==1
    assert sum(r["removed_fp"] for r in raw)==3
    assert sum(r["added_tp"] for r in raw)==2


def test_within_category_interpillar_error():
    t = {"i":["a","b"],"j":["c","d"]}
    groups = {"x":list("abcd")}
    r, = [r for r in y.classify(groups,groups,t,set()) if r["retained_tp"]]
    assert r["first"]==r["second"]=="negative_many"
    assert r["retained_fp"]==4 and r["retained_tp"]==2


def test_wrong_universe_and_reverse_check(monkeypatch):
    c,n,t,s = study()
    n1 = deepcopy(n)
    n1["p"].remove("m")
    with pytest.raises(ValueError,match="universe"):
        list(y.classify(c,n1,t,s))
    with pytest.raises(ValueError,match="Unrecognized"):
        y.rows({},t,set(),{"missing"})
    f = y.direction
    def changed(groups,*args):
        both,other = f(groups,*args)
        if groups is n:
            both[1,1,"fp"]+=1
        return both,other
    monkeypatch.setattr(y,"direction",changed)
    with pytest.raises(ValueError,match="Intersection"):
        list(y.classify(c,n,t,s))
