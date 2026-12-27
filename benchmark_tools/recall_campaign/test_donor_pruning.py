from itertools import combinations, permutations
from io import StringIO

import numpy as np
import pytest
from Bio import Phylo

from common import HERE, digest
import donor_pruning as p
from graft import ancestral_table


def topology():
    return ancestral_table(Phylo.read(StringIO("(((a,b),(c,d)),e);"),"newick"),dict(enumerate("abcde")))


def direct(n,edges,sp,lca):
    relation = set(edges) | {(j,i) for i,j in edges}
    p4,p3 = set(),set()
    for x,y,z in permutations(range(n),3):
        if (x,y) not in relation or (y,z) not in relation or (x,z) in relation:
            continue
        a,b,c = sp[x],sp[y],sp[z]
        if lca[a,b]!=lca[c,b] or lca[a,c]==lca[a,b]:
            p3.update(((x,y),(y,z)))
        for w in range(n):
            if w not in (x,y,z) and (z,w) in relation and (x,w) not in relation and (y,w) not in relation:
                p4.update(((x,y),(y,z),(z,w)))
    return {e:int(e in p4)+2*int(e in p3) for e in edges}


@pytest.mark.parametrize("taxa",[[0,1,2,3,4],[0,0,2,3,3]])
def test_all_five_vertex_graphs(taxa):
    lca = topology()
    n = len(taxa)
    edges = [(x,y) for x,y in combinations(range(n),2) if taxa[x]!=taxa[y]]
    side = p.masks(taxa,lca)
    for i in range(1<<len(edges)):
        actual = [pair for j,pair in enumerate(edges) if i>>j&1]
        graph = p.adjacency(n,actual)
        test = p.judge(graph,taxa,side)
        expected = direct(n,actual,taxa,lca)
        assert {e:test(*e) for e in actual}==expected
        old,new = actual[::2],actual[1::2]
        graph = p.adjacency(n,old)
        for restriction in (None,side):
            pool = new.copy()
            while True:
                flags = direct(n,old+pool,taxa,lca)
                keep = [e for e in pool if flags[e] & (3 if restriction else 1)==0]
                if keep==pool:
                    break
                pool = keep
            selected,loss = p.prune(graph,taxa,new,range(len(new)),restriction)
            assert [new[j] for j in selected]==pool
            assert sum(sum(x.values()) for x in loss)+len(pool)==len(new)


def products(order):
    sp = np.array([0,0,1,2,3])[order]
    n = len(sp)
    index = np.argsort(order)
    def new(g,pairs):
        keys = sorted(min(index[i],index[j])*n+max(index[i],index[j]) for i,j in pairs)
        membership = np.asarray(g)[order]
        return p.Product(membership,membership,np.array(keys,np.int64))
    a = new([0,1,0,2,3],[(0,2)])
    b = new([0]*n,[(0,3),(1,2),(1,3),(2,3),(3,4)])
    return a,b,sp


def test_independent_of_order_and_projection():
    expected = None
    for order in permutations(range(5)):
        order = np.array(order)
        a,b,sp = products(order)
        saved,log,stats = p.fixed(a,b,sp,topology())
        assert len(saved["raw"])==5 and len(saved["slots"])==4
        assert stats["occupied"]==1 and stats["multi"]==2
        assert {r["rule"] for r in log}==set(p.RULES[2:])
        out = {}
        for k,keys in saved.items():
            result = p.combine(a,keys,sp)
            assert set(a.pairs)<=set(result.pairs)
            out[k] = {tuple(sorted((order[x],order[y]))) for x,y in zip(*np.divmod(keys,5))}
        if expected is None:
            expected = out
        assert expected==out


def test_unchanged_candidate_and_empty_results():
    assert digest(HERE/"DONOR_PRUNING.md")==p.LOCK
    a,b,sp = products(np.arange(5))
    a.candidate[:] = 2
    saved,steps,counts = p.fixed(a,b,sp,topology())
    assert counts["proposals"]==0 and all(not len(v) for v in saved.values())
    assert len(steps)==4 and all(not r["remaining"] for r in steps)


def test_repeated_taxa_have_compatible_triples():
    sp = np.array([0,0,1])
    g = np.arange(3)
    a = p.Product(g,g,np.array([],np.int64))
    b = p.Product(g*0,g*0,np.array([2,5],np.int64))
    saved,_,_ = p.fixed(a,b,sp,topology())
    assert not len(saved["unique"])
    assert np.array_equal(saved["vacant"],b.pairs)
    assert len(set(p.combine(a,saved["vacant"],sp).groups))==1
    with pytest.raises(ValueError):
        p.combine(a,np.array([1],np.int64),sp)
