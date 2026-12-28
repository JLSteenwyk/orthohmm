"""The exposure diagnostic must neither conflate IDs nor count repeated targets as queries."""
import pytest

import yeast_screen as study


def test_preserve_interior_stop_and_ambiguity(tmp_path):
    f = tmp_path/"s.fa"
    f.write_text(">x one\nab\nc*\n>y\nABC\n>z\nA*BC\n>t\nABC**\n>u\nAXC\n")
    data = dict(study.sequences(f))
    assert data["x"]==data["y"] and len(set(data.values()))==4
    f.write_text(">x\n*\n")
    with pytest.raises(ValueError):
        list(study.sequences(f))


def test_distinguish_genes_targets_sequences_and_unscored():
    targets = {"one":[("x","s"),("y","s"),("q","g")],"two":[("z","s"),("a","unlabeled")]}
    data,matches = study.exact({"a":"s","b":"s","c":"unlabeled","q":"k"},targets,{"a":0,"b":0,"q":1})
    assert matches=={"one":["a","b"],"two":["a","b","c"]}
    assert data[0]["queries"]==2 and data[0]["distinct"]==1
    assert data[-1]==dict(panel="union",targets=5,matching_targets=4,queries=3,distinct=2,labeled=2,
                          unlabeled=1,pillars=1)


def test_only_one_accepted_correction():
    key,name,prior,current = study.CHANGE
    old = {key:{name:prior,"z":"shared"}}
    expected = {key:{name:current,"z":"shared"}}
    study.compare(old,expected)
    for other in (old,{key:{name:current}},{key:{name:current,"z":"changed"}},{}):
        with pytest.raises(ValueError):
            study.compare(old,other)


def test_switch_counts_both_directions():
    assert study.transition("gene",{0,1},{1,2},set(range(5)))==dict(
        unit="gene",total=5,before=2,after=2,both=1,lost=1,gained=1,neither=2)
    with pytest.raises(ValueError):
        study.transition("gene",{0},{1},{0})


def test_scan_requires_same_pillar_assignments(tmp_path):
    f = tmp_path/"hits.tsv"
    f.write_text("a\t1\nb\t2\nx\t3\n")
    r = {"hits":{"path":str(f)},"matching_query_proteins":3,"reference_pillars_with_hit_ids":["p"]}
    assert study.scan(r,{"a":"p","b":"p"})==({"a","b","x"},{"p"})
    with pytest.raises(ValueError):
        study.scan(r,{"a":"p","b":"q"})
