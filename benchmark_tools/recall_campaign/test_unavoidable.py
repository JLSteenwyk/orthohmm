from itertools import combinations, product
from io import StringIO

from Bio import Phylo
import numpy as np
import pytest

from common import HERE, digest
import donor_pruning as graph
from family_exchange import Product
from graft import ancestral_table
from test_donor_pruning import direct
import unavoidable as op
import unavoidable_decode as check


def tree():
    return ancestral_table(Phylo.read(StringIO("(((a,b),(c,d)),e);"),"newick"),dict(enumerate("abcde")))


def brute_edges(old,pairs,sp,lca):
    possible = set()
    for use in product((False,True),repeat=len(pairs)):
        keep = [p for p,include in zip(pairs,use,strict=True) if include]
        flags = direct(len(sp),old+keep,sp,lca)
        if not any(flags[e] for e in keep):
            possible.update(keep)
    return possible


def verify(old,pairs,sp,lca,weights):
    allowed = graph.masks(sp,lca)
    fixed = graph.adjacency(len(sp),old)
    edges = lambda pairs:np.asarray(pairs,np.int64).reshape(-1,2)
    step,cause = check.audit(np.asarray(sp),lca,edges(old),edges(pairs),np.asarray(weights,np.int8))
    subset = list(range(len(pairs)))
    for j,name in enumerate(op.RULES):
        left,h = op.withdraw(fixed,sp,pairs,subset,allowed,name,weights)
        assert left==np.flatnonzero(step[j]==0).tolist()
        assert len(h)==step[j].max(initial=0)
        for k,rows in enumerate(h,1):
            assert rows==[(i,int(cause[j,i])) for i in np.flatnonzero(step[j]==k)]
        kept = [pairs[i] for i in left]
        if name=="envelope":
            assert brute_edges(old,pairs,sp,lca).issubset(kept)
            subset = left
        else:
            flags = direct(len(sp),old+kept,sp,lca)
            assert not any(flags[e] for e in kept)
    return step


def test_exhaustive():
    assert digest(HERE/"UNAVOIDABLE.md")==op.LOCK
    sp = [0,1,2,3]
    lca = tree()
    edges = list(combinations(range(4),2))
    for labels in product(range(3),repeat=6):
        old = [e for e,j in zip(edges,labels,strict=True) if j==1]
        offers = [e for e,j in zip(edges,labels,strict=True) if j==2]
        verify(old,offers,sp,lca,[i%4 for i in range(len(offers))])


def test_copies_and_ties():
    sp = [0,1,1,2,4]
    lca = tree()
    edges = [(x,y) for x,y in combinations(range(5),2) if sp[x]!=sp[y]]
    rng = np.random.default_rng(61994)
    difference = cascade = 0
    for _ in range(200):
        tags = rng.integers(0,3,len(edges))
        old = [e for e,j in zip(edges,tags,strict=True) if j==1]
        offers = [e for e,j in zip(edges,tags,strict=True) if j==2]
        levels = rng.integers(0,4,len(offers)).tolist()
        step = verify(old,offers,sp,lca,levels)
        difference += np.any((step[1]==0)!=(step[2]==0))
        cascade += (step[0]>1).any()
    assert difference and cascade


def test_block_selection():
    lca = tree()
    sp = np.arange(5)
    groups = np.array([0,1,0,1,2])
    a = Product(groups,groups,np.array([2,8]))
    slots = np.array([1,3,4,7,9,13,14,19])
    evidence = dict(clear=slots[1:-1],one=slots[2:-2],quartet=slots[3:-3])
    tiers = op.levels(slots,evidence)
    assert tiers.tolist()==[0,1,2,3,3,2,1,0]
    sets,steps,reasons = op.select(a,sp,lca,slots,tiers)
    assert all(np.array_equal(u,v) for u,v in zip(check.replay(
        a,sp,lca,slots,tiers),(steps,reasons),strict=True))
    history = op.history(steps,reasons,tiers)
    for key,values in sets.items():
        rows = [r for r in history if r["rule"]==key]
        assert rows[-1]["remaining"]==len(values)
    with pytest.raises(ValueError,match="nested"):
        op.levels(slots,dict(evidence,one=slots))
    with pytest.raises(ValueError,match="Invalid"):
        op.select(a,sp,lca,slots[::-1],tiers)
    with pytest.raises(ValueError,match="mandatory"):
        op.withdraw([2,1],[0,1],[(0,1)],[0],None,"tiered",[1])


def test_none():
    groups = np.arange(2)
    codes = np.array([],np.int64)
    a = Product(groups,groups,codes)
    level = np.array([],np.int8)
    sets,steps,reasons = op.select(a,groups,tree(),codes,level)
    assert all(len(x)==0 for x in sets.values())
    assert len(op.history(steps,reasons,level))==3
