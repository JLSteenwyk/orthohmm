from io import StringIO

from Bio import Phylo
import numpy as np
import pytest

from matched_risks import compress, thirds, tip_features, indicators


def test_sister_relative_paths_not_raw_branches():
    tree = Phylo.read(StringIO("((A:2,B:1):1,C:3);"),"newick")
    d = np.array([[0.,3.,6.],[3.,0.,5.],[6.,5.,0.]])
    gaps,ratio = tip_features(tree,["A","B","C"],d)
    assert gaps.tolist()==[3.,3.,5.]
    assert ratio==pytest.approx([1/3,-1/3,.5/5.5])
    assert np.diag(d).sum()==0
    with pytest.raises(ValueError):
        tip_features(tree,["A","B","D"],d)


def test_preserve_tied_limits_and_empty_group():
    high,low,a,b = thirds(np.array([.5,.5,1.,.5]),np.array([True,True,False,True]))
    assert high.all() and not low.any() and a==b==.5


def test_counts_preserve_support_and_skip_double_empty_units():
    u = np.array([0,0,2,2,3,4])
    a = np.array([1,0,1,0,1,0],bool)
    b = np.array([0,1,0,1,0,0],bool)
    peer = np.array([1,1,0,0,0,1],bool)
    calls = indicators(a,b,peer)
    x,y = list(compress(u,calls,a,b))
    assert (x["units"],x["a_n"],x["b_n"],x["a_lost"])==(1,1,0,1)
    assert (y["units"],y["a_n"],y["b_n"],y["b_added"])==(2,1,1,2)
    assert y["a_of_only"]==y["b_oh_only"]==y["a_peer"]==1
    assert not list(compress(u,calls,b & a,b & a))
    with pytest.raises(ValueError):
        list(compress(u,calls,b,b))
