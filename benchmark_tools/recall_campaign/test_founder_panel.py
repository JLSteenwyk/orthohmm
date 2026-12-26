import random
import pytest

import founder_panel as study


def test_founder_prior_and_copy_identity():
    panel = study.panel
    tree = panel.tree(24,random.Random(42))
    rows = []
    for i,kind in enumerate(study.DESIGN):
        root,tips,pairs,info = study.history(tree,827,i,kind)
        text = panel.newick(root,True)
        assert panel.independent(text)==(set(tips),pairs)
        rows.append(dict(tree=text,origins=tips,index=i,**info))
    summary = list(study.verify(rows))
    assert sum(v["origins"] for v in summary)==84
    assert {(v["stem"],v["depth"]) for v in summary if v["kind"]=="ancient"}=={
           (.03,3),(.30,3),(.03,4),(.30,4)}
    rows[-1]["kind"] = "single"
    with pytest.raises(ValueError):
        list(study.verify(rows))


def test_pruned_branch_preserves_elapsed_path():
    B = study.panel.Branch
    model = B("D",.3,(B("x",.1),B("z",.5)))
    assert study.prune(model,set()) is None
    assert study.prune(model,{"x"})==B("x",.4)
