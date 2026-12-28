from pathlib import Path

import pytest

import journal_groups as j


def test_masks_and_disjoint_reference():
    refs = [({"a","b","c"},{"x"}), ({"d","e"},{"b"})]
    stats,cells = j.intersections(refs,[["a","b","d","x","q"],["c"],["unlabelled"]],{"q"})
    assert stats == dict(groups=3, assigned=7, singletons=2, overlap=0, reference_overlap=0)
    assert cells == [
        dict(unit=1,group=1,n=3,hit=2,size=5,masked=1,extra=1),
        dict(unit=2,group=1,n=2,hit=1,size=5,masked=1,extra=1),
        dict(unit=1,group=2,n=3,hit=1,size=1,masked=0,extra=0)]
    with pytest.raises(ValueError,match="overlap"):
        j.intersections([*refs,({"b","z"},set())],[["a"]],set())


@pytest.mark.parametrize("repeated,labelled", [("x",0),("b",1)])
def test_keep_overlapping_inventory(repeated,labelled):
    stats,_ = j.intersections([({"a","b"},set())],[["a",repeated],["z",repeated]],set())
    assert (stats["overlap"],stats["reference_overlap"])==(1,labelled)


@pytest.mark.parametrize("data", [[], [["a","a"]], [[]], [["unlabelled"]]])
def test_invalid_or_absent(data):
    with pytest.raises(ValueError):
        j.intersections([({"a","b"},set())],data,set())


def test_publisher_versioned_ids_and_namespaces(monkeypatch):
    monkeypatch.setattr(j,"ADDITIONAL",{"T"})
    groups,extra,info = j.from_sheet([(None,),("OG1: S.ID123.1, T.ID123.1",)],
                                      {"ID123.1":"S.version1"})
    assert groups==[["ID123.1","T.ID123.1"]] and extra=={"T.ID123.1"}
    assert info==dict(capped=0,unknown=0,malformed=0,rows=1,species=2,outside=1,different_species=0)


@pytest.mark.parametrize("value,key", [
    ("OG1: a","malformed"),("OG1: Q.1","unknown"),("OG1: A.1, A.1","malformed"),
    ("OG1: A.1"+" "*32759,"capped"),("OG1 A.1","malformed")])
def test_do_not_guess_missing_ids(value,key):
    assert j.from_sheet([(value,)],{"1":"A.input"})[-1][key]


def test_numeric_reference_rows():
    source = "\n".join("  "+n+"  0 2.00 3 4 5.123 6 0.7 8 9" for n in j.SHEETS)
    r = j.printed(source)
    assert len(r)==3 and r[-1]["entropy"]=="0.7" and r[0]["precision"]=="6"
    for bad in [source+"\n"+source, source.replace("6 0.7","6"), source.replace("5.123","nan")]:
        with pytest.raises(ValueError):
            j.printed(bad)


def test_changed_formula_inputs(monkeypatch):
    class Study:
        def read(self,*_):
            return [dict(counts_sha="x")]
    with pytest.raises(ValueError,match="Different R827"):
        j.local(Study(),None,"mode","arm",Path("."),{"counts_sha":"y"})
