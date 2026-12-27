from io import StringIO
from types import SimpleNamespace

import numpy as np
import pytest
from Bio import Phylo
import observed_rescue as r


def test_terminal_asymmetry_uses_sisters():
    tree = Phylo.read(StringIO("((a:1,b:2):1,c:3);"),"newick")
    assert np.allclose(r.terminal(tree,["c","b","a"]),[1.2,2,.5])
    other = Phylo.read(StringIO("(a:0,b:2);"),"newick")
    assert np.isnan(r.terminal(other,["b","a"])[0])
    with pytest.raises(ValueError):
        r.terminal(tree,["b","c"])


def test_first_original_attribution_exclusive():
    truth = np.ones(5,bool)
    ev = {name:np.zeros(5,bool) for name in ("final","root","events","candidate","pre_refine",
         "initial","multipass","profile","connected","significant","would_pass")}
    ev["final"][0] = True
    ev["pre_refine"][1] = True
    ev["root"][2] = True
    ev["connected"][:4] = True
    target = SimpleNamespace(positive=truth,present=truth,eligible=truth)
    found = dict(r.original(ev,target))
    assert np.array_equal(sum(v.astype(int) for v in found.values()),[0,1,1,1,1])
    assert found["membership"][2] and found["different_leiden"][3]
    assert found["insufficient_direct_score"][4] and found["copy_or_refinement"][1]


@pytest.mark.parametrize("qfo",[True,False])
def test_refinement_obeys_pair_scope(qfo):
    survived,split = r.refinement(np.array([0,0,0,0,0,1]),np.array([1,1,2,1,2,2]),
                                  np.array([0,0,0,1,1,1]),np.zeros(5,int),np.arange(1,6),qfo)
    assert list(survived)==[not qfo,False,True,False,False]
    assert list(split)==[False,not qfo,False,True,False]


def test_empty_swiss_contrasts_keep_boolean_arrays():
    mask = {"multiple_Pfam":np.array([False,True,False])}
    empty = r.subset(mask,set())["multiple_Pfam"]
    assert empty.dtype==bool and not len(~empty)
    assert list(r.subset(mask,{2,1})["multiple_Pfam"])==[True,False]


def test_empty_negatives_and_directed_ob_pairs():
    ref = SimpleNamespace(name="OrthoBench",macro=False)
    x,y,k = r.negatives(ref,set())
    assert not len(x) and not len(y) and k is None
    x,y,k = r.negatives(ref,{(0,1,2),(1,2,1)})
    assert list(x)==[1,2] and list(y)==[2,1]
