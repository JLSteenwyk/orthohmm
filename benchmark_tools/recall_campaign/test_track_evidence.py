from io import StringIO
import numpy as np
import pytest
from Bio import Phylo

import track_evidence as model
from graft import ancestral_table


def leaders(sp,edges):
    rows = [[] for _ in sp]
    for x,y in edges:
        rows[x].append(y)
        rows[y].append(x)
    columns = [x for row in rows for x in sorted(row,key=lambda i:sp[i])]
    return model.Leaders(np.cumsum([0]+list(map(len,rows))),np.array(columns,np.int32),
                         np.ones(len(columns)),np.zeros(len(columns)))


def example():
    # 2,3 attach to the same ancestral branch. 4 is outside them, 5 inside.
    tree = Phylo.read(StringIO("((((0,5),1),(2,3)),4);"),"newick")
    lca = ancestral_table(tree,{i:str(i) for i in range(6)})
    sp = np.array([0,1,0,1,2,2,3,3,4,5],np.int32)
    return sp,lca


def test_parallel_lineages_and_shared_outgroup():
    sp,lca = example()
    links = [(0,4),(1,5),(2,5),(3,4),(0,6),(1,7),(2,7),(3,6),
             (0,8),(1,8),(0,9),(1,9)]
    h = leaders(sp,links)
    keys = np.array([1,3,12])
    def output():
        return model.observed(keys,sp,lca,h,model.tracks(sp,h)).tolist()
    assert output()==[[[1,1,1]]*2,[[1,0,0]]*2,[[1,0,0]]*2]
    # One-sided tie invalidates the reciprocal, not just the forward lookup.
    for gene,species in ((2,2),(2,3)):
        i = model.rec._find(sp,h,gene,species)
        h.runner_up[i] = 1.
    assert output()[0]==[[1,1,0]]*2
    for species in (2,3):
        h.runner_up[model.rec._find(sp,h,3,species)] = .99
    assert output()[0]==[[1,1,0],[1,0,0]]


def test_only_outgroups_and_distinct_attachments():
    sp,lca = example()
    edges = [(0,t) for t in (4,6,8,9)]+[(1,t) for t in (4,6,8,9)]
    h = leaders(sp,edges)
    obs = model.observed(np.array([1]),sp,lca,h,model.tracks(sp,h))
    assert obs.tolist()==[[[2,0,0]]*2]


def test_unique_eligible_missing_calls_only():
    sp,lca = example()
    h = leaders(sp,[(0,1),(0,4),(2,3),(3,6)])
    g = np.arange(len(sp))
    g[0] = 1
    pre = np.zeros_like(sp)
    prior = np.array([1])
    inside,free = model.opportunity(sp,h,g,pre,prior)
    assert not len(inside)
    assert free.tolist()==[23,36]
    with pytest.raises(ValueError):
        model.propose(sp,lca,h,g,pre,np.array([2]))
