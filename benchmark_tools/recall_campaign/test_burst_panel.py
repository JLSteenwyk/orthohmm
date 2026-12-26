import random
import pytest
from burst_panel import independent,history,leaves,newick,simulate,tree


def test_event_lca_vs_copy_identity():
    species = tree(12,random.Random(19))
    def depth(t):
        if not t.children:
            return [t.length]
        return [t.length+d for b in t.children for d in depth(b)]
    assert depth(species)==pytest.approx([1.]*12)
    for index,kind in enumerate(("burst","ancient","single","burst","ancient")):
        root,owners,pairs,info = history(species,11,index,kind)
        assert independent(newick(root,True))==(set(owners),pairs)
        if kind=="single":
            assert len(pairs)==66
        if kind=="ancient":
            assert len(pairs)<66
        if kind=="burst":
            assert len(set(leaves(root)))>12
        assert all(owners[x][0]!=owners[y][0] for x,y in pairs)
    with pytest.raises(ValueError):
        independent("(a:1,b:2)X;")


def test_fixed_synthetic_draw():
    root,_,_,_ = history(tree(5,random.Random(6)),1,0,"single")
    x = simulate(root,25,.5,919)
    assert x==simulate(root,25,.5,919)
    assert x!=simulate(root,25,.5,920)
