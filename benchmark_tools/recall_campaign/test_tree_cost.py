import pytest
import dendropy
import tree_cost as t


def test_example_selection_deterministic():
    sample={"c":(1,2,3),"b":(3,), "a":(2,)}
    assert dict(t.examples(sample,2))=={"base":["a","c"],"tail":["b","c"]}
    with pytest.raises(ValueError):
        list(t.examples({},5))


def test_profile_tree_equality_and_tampering():
    tree=dendropy.Tree.get(data="((A,B),C);",schema="newick",rooting="force-rooted")
    owners=dict(a="A",b="B",c="C",d="A")
    genes=tuple(owners)
    a,b,c,d=t.pp._gene_tokens(genes)
    raw=f"(({a}:1,{b}:1):1,{c}:1,{d}:2);"
    args=raw,"family",genes,tree,owners,t.cross.CONFIG,True,False
    text,out=t.pp._choose_reconciliation(*args,())
    ck=dict(family_id="family",raw_tree_sha256=t.sha(raw),root_choice=out.root_choice,
            rooted_tree_sha256=t.sha(text+"\n"),annotated_tree_sha256=t.sha(out.reconciliation.annotated_newick+"\n"))
    run=[("family",(ck,args,()))]
    first=t.evaluate(run,"protected")
    assert first[0]["sha"]==t.evaluate(run,"protected")[0]["sha"]
    assert t.summary("all","protected",first)["proteins"]==4
    ck["rooted_tree_sha256"]="different"
    with pytest.raises(ValueError):
        t.evaluate(run,"protected")
