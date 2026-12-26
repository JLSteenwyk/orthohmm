import pytest
import synteny_panel as p


def test_call_once():
    header=["SITE","BESTPROB","sp1","sp2","xy1","xy2"]
    site=["0",".95","X","NONE","B","C"]
    species,positions=p.tracks(header,[site])
    assert species==["sp","xy"] and positions==[(.95,{"X":(0,0),"B":(1,0),"C":(1,1)})]
    for x in (site[:5]+["B"],["1",*site[1:]],["0","nan",*site[2:]]):
        with pytest.raises(ValueError):
            p.tracks(header,[x])
    with pytest.raises(ValueError):
        p.tracks(header,[site,["1",*site[1:]]])


def test_identifier_matching_independent_of_order():
    table={"X_1":0,"Y":1,"PAC:01_0":2}
    assert p.match(["Y","PAC_01","X"],table)=={"X":"X_1","Y":"Y","PAC_01":"PAC:01_0"}
    for names in (["Y","X"],["Y","Y","X"],["Y","X","PAC_0"]):
        with pytest.raises(ValueError):
            p.match(names,table)
    with pytest.raises(ValueError):
        p.match(["Z"],{"Z_1":0,"Z_2":1})


def test_translation_repairs():
    aa,d=p.convert("ATGNNNTAAATGTAAC")
    assert aa=="MXXM" and d["trim"]==d["terminal"]==d["internal"]==1
    assert d["non_acgt"]==3 and d["x"]==2 and d["repair"]==1
    aa,d=p.convert("ATGTAA")
    assert aa=="M" and d["repair"]==0
    with pytest.raises(ValueError):
        p.convert("TAG")
