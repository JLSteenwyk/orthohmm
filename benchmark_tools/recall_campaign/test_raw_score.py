import io
import numpy as np
import pytest

import direct_groups as groups
import direct_qfo as qfo
import raw_score as score


def test_adjacent_not_transitive_or_repeated():
    refs = [(set("abc"),set("e")),(set("de"),set())]
    evidence = [set(s) for s in ("abe","bcd","ab")]
    rows,stats = groups.evaluate("ob",refs,evidence)
    assert stats==dict(groups=3,assigned=5,overlap=2)
    assert rows==[(2,2,1,.5),(0,4,1,1.)]
    result = score.summary("OrthoBench",rows)
    assert result["tp"]==2 and result["fp"]==6 and result["fn"]==2
    assert result["precision"]==pytest.approx(1/6)
    assert result["recall"]==pytest.approx(1/2.5)


@pytest.mark.parametrize("study",["three","ygob"])
def test_unknowns_are_not_negative_and_false_calls_split_between_families(study):
    refs = [(set("ab"),set()),(set("cd"),set())]
    rows,_ = groups.evaluate(study,refs,[set("acx"),set("acy"),set("cdy")])
    assert rows==[(0,.5,1,1.),(1,.5,0,1.)]
    assert score.summary(study,rows)["f1"]==pytest.approx(.5)


@pytest.mark.parametrize("contents", [["a","ab"],["a","a"],["aa"],["x"],[""]])
def test_bad_partition(contents):
    with pytest.raises(ValueError):
        list(groups.group_inventory(contents,{"a":0,"b":1},complete=True))


def test_formats(tmp_path):
    p = tmp_path/"data"
    for parser,text in [
            ("named","Root4: a b\n"),("read_clusters","a b\n"),("flat","a b\n"),
            ("of_native","OG3: a b\n"),("iter_fastoma","Group\tProtein\nX\ta\nX\tb\n"),
            ("iter_orthomcl","ORTHOMCL0(2 genes,2 taxa):\t a(AA) b(BB)\n")]:
        p.write_text(text)
        assert list(groups.read_groups(p,parser))==[["a","b"]]
    with pytest.raises(ValueError,match="collision"):
        groups.memberships([],{"a:":1,"a_":2},restore=True)


def test_swiss_macro_mean_rounds_each_axis():
    r = score.summary("SwissTrees",[(1,2,7,1),(3,7,0,1)])
    assert r["precision"]==round((3/7+5/14)/2,8)
    assert r["recall"]==round((3/12+5/7)/2,8)
    assert r["f1"]==pytest.approx(2/(1/r["precision"]+1/r["recall"]))
    with pytest.raises(ValueError,match="Unbalanced"):
        score.counts([(1,.5,0,1)])


def reference(data):
    return ("ReconciledTrees := table():\nReconciledTrees['t'] := RecTreeCase('t','description',{1,2,3},"
            "table([{"+data+"}],unassigned),Tree(Leaf('A',0),0,Leaf('B',0))):\n")


def test_buckets_keep_ineligible_positive():
    dataset = qfo.trees(reference("[{1,2},['S']]},{[{2,3},['D']],[{1,3},['S']]"))
    assert qfo.tree_counts(dataset,lambda x,y:y!=2)==[(1,1,1,1.)]


@pytest.mark.parametrize("data",["","[{1,2},['X']]","[{1,2},['S']],[{2,1},['D']]",
                                 "[{1,1},['S']]","[{1,2},['S']],other","[{1,2},['S']],"])
def test_drw_not_silently_filtered(data):
    with pytest.raises(ValueError):
        qfo.trees(reference(data))


def test_vgnc_ordered_symbols_and_mutual_taxon_eligibility():
    truth,symbols = qfo.vgnc([(1,2,"A"),(1,3,"B"),(4,5,"A"),(6,7,"C")])
    assert truth[1,2]=="A" and symbols[1]=="B"
    sp = {1:1,2:2,3:2,4:1,5:2,6:3,7:4}
    assert list(qfo.eligible_errors([(2,4),(3,4),(1,6),(1,4)],symbols,sp))==[(3,4)]
    with pytest.raises(ValueError):
        qfo.vgnc([(1,2,"A"),(2,1,"A")])


def test_cross_species_and_duplicate_checks():
    ids = {"x":2,"y":3,"z":4}
    sp = {2:"A",3:"B",4:"A"}
    with pytest.raises(ValueError):
        list(qfo.native(io.StringIO("x\tz\n"),False,ids,sp))
    header = "gene_a\tspecies_a\tgene_b\tspecies_b\n"
    with pytest.raises(ValueError):
        list(qfo.native(io.StringIO(header+"x\tB\ty\tA\n"),True,ids,sp))
    data = list(qfo.native(io.StringIO("y\tx\nz\ty\n"),False,ids,sp))
    assert qfo.restrict(np.array(data),{2,3})=={(2,3)}
    with pytest.raises(ValueError,match="Duplicate"):
        qfo.restrict(np.array(data*2),{2,3})


def test_coverage_is_order_sensitive_only_at_unit_level():
    data = [(4,1,5,1.),(5,2,4,1.)]
    assert score.summary("Three Kingdoms",data)==score.summary("Three Kingdoms",data[::-1])
    assert score.sufficient(data)!=score.sufficient(data[::-1])
