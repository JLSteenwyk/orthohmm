from io import StringIO
from itertools import combinations, permutations

import numpy as np
import pytest
from Bio import Phylo

from common import HERE,digest
from family_exchange import Product
from graft import ancestral_table
import path_quartets as base
import witness_decode as read
import witness_model as model


def conditions():
    text = "(((a,b),c),(d,e));"
    lca = ancestral_table(Phylo.read(StringIO(text),"newick"),dict(enumerate("abcde")))
    return lca,base.distances(text,list("abcde"))


def test_lock_and_input():
    assert digest(HERE/"DUAL_WITNESSES.md")==model.LOCK
    sp = np.array([0,1,1])
    for links in ([1,1],[1,2],[5],[-1],[10],[2,1]):
        with pytest.raises(ValueError):
            model.restore(sp,np.array(links))
    top = model.restore(sp,np.array([2]))
    with pytest.raises(ValueError):
        model.signals(np.array([1]),sp,top,conditions()[1])
    with pytest.raises(ValueError):
        model.screens(np.array([[2,0,1,2]]))


def test_separate_ranking_with_ties_and_query_boundaries():
    sp = np.array([0,1,1,1,2,3,2,4,0])
    rng = np.random.default_rng(948)
    for stride in (1,2,4,9,17):
        q,t = np.divmod(rng.permutation(81)[:50],9)
        w = rng.integers(1,4,size=len(q)).astype(float)
        batches = [(q[:22],t[:22],w[:22]),(q[22:],t[22:],w[22:])]
        expected,meta = base.neighbors(sp,batches)
        top,ties,unique = read.rebuild(sp,batches,stride)
        np.testing.assert_array_equal(top,expected)
        assert ties==meta["tied"] and unique==meta["unique"]
    with pytest.raises(ValueError):
        read.rebuild(sp,batches+batches)


def test_joint_corroboration_all_graphs():
    sp = np.arange(5,dtype=np.int32)
    lca,dist = conditions()
    possible = np.array([i*5+j for i,j in combinations(range(5),2)])
    for m in range(1<<len(possible)):
        offers = possible[m>>np.arange(len(possible)) & 1 != 0]
        top = model.restore(sp,offers)
        signal = model.signals(offers,sp,top,dist)
        info,expected = read.find(sp,lca,top,possible)
        np.testing.assert_array_equal(signal,info)
        for rule,mask in zip(model.SOURCES,model.screens(signal),strict=True):
            np.testing.assert_array_equal(offers[mask],expected[rule])


def test_conflict_local_to_pair():
    sp = np.array([0,1,2,2,3,4])
    links = np.array([1,2,9])
    top = model.restore(sp,links)
    info = model.signals(links,sp,top,conditions()[1])
    assert info[:,1].tolist()==[1,0,0]
    assert model.screens(info)[1].tolist()==[False,True,True]


def compare(a,sp,lca,keys,info):
    proposed,history,_ = model.reduce_sets(a,sp,lca,keys,info)
    assert tuple(proposed)==model.RULES
    assert {r["rule"] for r in history}==set(model.RULES[4:])
    expected = read.reconstruct(a,sp,lca,{k:proposed[k] for k in model.SOURCES})
    for k,v in proposed.items():
        np.testing.assert_array_equal(v,expected[k])
    return proposed


def test_pruning_does_not_commute_with_screening():
    # A single good contact is blocked by a contradictory wedge.
    # Filtering that other proposed edge first rescues the contact.
    lca,_ = conditions()
    sp = np.arange(5)
    empty = np.array([],np.int64)
    a = Product(sp,sp,empty)
    keys = np.array([1,2])
    info = np.array([[2,0,2,2],[0,1,0,0]])
    result = compare(a,sp,lca,keys,info)
    assert not len(result["pruned_direct"])
    assert result["pruned_quartet"].tolist()==[1]
    assert not any(v.size for v in compare(a,sp,lca,empty,info[:0]).values())


def test_pruning_mixed_orders():
    lca,_ = conditions()
    previous = None
    for order in permutations(range(5)):
        order = np.array(order)
        inverse = np.argsort(order)
        def code(i,j):
            x,y = sorted((inverse[i],inverse[j]))
            return 5*x+y
        g = np.array([0,0,1,2,2])[order]
        a = Product(g,g,np.array(sorted([code(0,1),code(3,4)])))
        opts = [(code(0,2),[2,0,2,2]),(code(2,3),[0,1,0,0]),(code(1,2),[1,0,1,0])]
        keys,info = map(np.array,zip(*sorted(opts)))
        saved = compare(a,order,lca,keys,info)
        actual = {key:{tuple(sorted((order[k//5],order[k%5]))) for k in choices}
                  for key,choices in saved.items()}
        if previous is None:
            previous = actual
        assert actual==previous
