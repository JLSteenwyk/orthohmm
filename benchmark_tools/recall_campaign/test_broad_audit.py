"""Negative controls for nested-pair projection and missing outcomes."""
from itertools import product

import pytest
from broad_audit import observe,project,contrasts,ARMS,LABELS,design,cli,trim


def small():
    owners = dict(a="A",b="B",c="A",d="B")
    truth = dict(ortholog_pairs=[["a","b"],["c","d"]],families={"0":["a","b"],"1":["c","d"]})
    large = dict(ortholog_pairs=truth["ortholog_pairs"]+[["a","e"],["b","e"]],
                 families={"0":["a","b","e"],"1":["c","d"]})
    return (None,truth,None,owners),(None,large,None,dict(owners,e="C"))


def test_scores_on_common_pairs():
    anchor,full = small()
    refs = project(full,anchor)
    calls = {("a","b"),("a","d"),("a","e"),("b","e")}
    groups = [["a","b","d"],["e"],["c"]]
    large = observe({},refs["full"],calls,groups)
    shared = observe({},refs["shared48"],calls,groups)
    assert large["tp"]==3 and large["fp"]==1 and large["fn"]==1 and large["tn"]==3
    assert (shared["tp"],shared["fp"],shared["tn"],shared["fn"])==(1,1,1,1)
    assert shared["precision"]==shared["recall"]==shared["f1"]==.5
    assert shared["coverage"]==.75
    assert shared["groups"]==2 and shared["fragmented"]==shared["merged"]==1
    assert shared["singletons"]==1
    assert trim(groups,anchor[-1])==[["a","b","d"],["c"]]


def test_failures():
    anchor,full = small()
    failed = observe({},project(full,anchor)["full"],None,None)
    assert failed["attempt_f1"]==failed["attempt_recall"]==0
    assert failed["precision"] is failed["f1"] is failed["recall"] is None
    full[1]["ortholog_pairs"].pop(0)
    with pytest.raises(ValueError):
        project(full,anchor)


def test_contrasts():
    base,case = small()
    refs = {n:project(case,base) for n in design.SIZES}
    calls = {(n,s,m,a):{("a","b")} for n,s,m,a in product(design.SIZES,LABELS,cli.MODES,ARMS)}
    calls[50,"shared48","phy","recovery"] = {("c","d")}
    comparisons = list(contrasts(calls,refs,3))
    assert len(comparisons)==32+18
    assert sum(r["lost_tp"] for r in comparisons)==4
    assert sum(r["added_tp"] for r in comparisons)==4
    calls[50,"shared48","phy","recovery"] = None
    assert len(list(contrasts(calls,refs,3)))==46
