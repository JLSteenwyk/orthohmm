from itertools import combinations

import numpy as np
import pytest

import path_confirm as readback
from path_trial import alg,split,compared
from reference import Reference


@pytest.mark.parametrize("seed",range(12))
def test_random_graph_extraction(seed):
    rng = np.random.default_rng(seed)
    n = 60
    sp = np.arange(n)
    g = rng.integers(0,n//3,size=n)
    ordered = [(x,y) for x,y in combinations(range(n),2) if g[x]!=g[y] and rng.random()<.25]
    a,b = np.array(ordered).T
    contacts = alg.packed(a,b,n)
    links = alg.packed(g[a],g[b],n)
    votes = rng.integers(0,7,size=len(a))
    level = rng.integers(0,3,size=len(a))*(votes>=2)
    conflicts = (rng.random(len(a))<.08).astype(int)
    signals = np.column_stack([votes,conflicts,votes,level])
    for rule,choice,direct,info in alg.matches(n,contacts,links,signals):
        left,right,summary = readback.recount(n,contacts,links,signals,rule)
        assert np.array_equal(left,choice) and np.array_equal(right,direct) and info==summary
        current = np.empty(0,np.int64)
        a = alg.combine(g,current,sp,choice,direct)
        b = readback.reconstruct(g,current,sp,left)
        assert all(np.array_equal(x,y) for x,y in zip(a,b))


@pytest.mark.parametrize("name",("OrthoBench","VGNC","SwissTrees","TreeFam-A","Three Kingdoms"))
def test_scoring_incidences(name):
    # Four cross-group additions, one true, two false and one unlabelled for tree references.
    sp = np.array([0,0,1,1])
    start = np.array([0,0,1,1])
    after = np.zeros(4,int)
    control = np.empty(0,np.int64)
    added = np.array([2,3,6,7],np.int64)
    direct = np.array([2,6],np.int64)
    rows = [(0,0,2,True,False),(1,1,3,True,False)]
    if name in ("SwissTrees","TreeFam-A"):
        rows = rows[:1]+[(0,0,3,False,False),(0,1,2,False,False)]
    ref = Reference(name,rows,sp)
    ref.selected = set(range(4))
    if name in ("OrthoBench","Three Kingdoms"):
        ref.groups = {0:{0,2},1:{1,3}}
        ref.excluded = {0:{3},1:set()}
        ref.owner = {0:0,2:0,1:1,3:1}
    if name=="VGNC":
        ref.vgnc = {0:"a",2:"a",1:"b",3:"b"}
        ref.species_labels = {s:{"a","b"} for s in sp}
    a,b = compared(ref,start,control),compared(ref,after,added)
    parts = split(a,b,added,direct)
    events,u,v = readback.accrual(ref,added,direct)
    assert (u,v)==(parts["direct_scored"],parts["induced_scored"])
    assert np.array_equal(events.sum(1),(b.counts-a.counts)[:,:2])
    if name=="OrthoBench":
        assert parts["induced_fp"]==1 and parts["direct_fp"]==2 and u+v==4
    if name=="Three Kingdoms":
        assert events[0,0,1]==events[0,1,1]==.5
    if ref.macro:
        assert u+v==3
    with pytest.raises(ValueError,match="Missing supporting"):
        readback.accrual(ref,added[:1],direct)


def test_bad_join():
    g = np.array([0,1,0])
    with pytest.raises(ValueError,match="Invalid assignment"):
        readback.reconstruct(g,np.empty(0,np.int64),np.array([0,1,1]),np.array([1]))
