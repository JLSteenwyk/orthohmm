from itertools import product

import numpy as np
import pytest

from common import HERE,digest
from component_trial import outcome_tables
from family_exchange import Product
from reference import Reference
import witness_components as p


def make(order):
    # 0-1 is a pre-existing pair; 2 and 4 belong to one group but have no prior calls.
    n = len(order)
    number = np.argsort(order)
    def encode(links):
        return np.array(sorted(min(number[i],number[j])*n+max(number[i],number[j])
                               for i,j in links),np.int64)
    g = np.array([0,0,2,3,2,4])[order]
    a = Product(g,g,encode([(0,1)]))
    edges = [(0,2),(1,2),(1,3),(4,5)]
    return a,encode,edges


def test_preregistered():
    assert digest(HERE/"COMPONENT_WITNESSES.md")==p.LOCK


def test_packets_and_owners():
    order = np.arange(6)
    a,encode,edges = make(order)
    added = encode(edges)
    prior = dict(direct=added,clear=encode([edges[0],edges[2]]),
                 one=encode([edges[0]]),quartet=encode([]))
    idx,owner,bits,hits = p.screen(a,added,prior)
    assert len(bits)==2 and owner.tolist()==[0,0]
    assert idx.tolist()==[0,0,0,1]
    assert hits.tolist()==[[3,2,1,0],[1,0,0,0]]
    assert bits.tolist()==[55,17]
    chosen = {k:v.tolist() for k,_,v in p.products(added,idx,bits)}
    assert chosen["any_one"]==chosen["span_clear"]==added[:3].tolist()
    assert not chosen["span_one"] and not chosen["any_quartet"]


def test_empty_and_invalid():
    a,encode,edges = make(np.arange(6))
    none = {k:encode([]) for k in p.SOURCES}
    left = p.screen(a,encode([]),none)
    assert all(not v.size for v in left)
    with pytest.raises(ValueError):
        p.screen(a,encode(edges),dict(none,one=encode(edges)))
    with pytest.raises(ValueError):
        p.screen(a,a.pairs,none)
    with pytest.raises(ValueError):
        p.screen(a,encode(edges+edges),none)


def test_participant_order_and_every_pattern():
    rng = np.random.default_rng(952)
    for selection in product([False,True],repeat=4):
        for _ in range(12):
            order = rng.permutation(6)
            a,encode,edges = make(order)
            signal = encode([edge for edge,ok in zip(edges,selection) if ok])
            all_keys = encode(edges)
            idx,owner,bits,h = p.screen(a,all_keys,{k:signal for k in p.SOURCES})
            assert len(np.unique(owner))==1 and h[:,0].sum()==sum(selection)
            for k,_,subset in p.products(all_keys,idx,bits):
                large = (selection[2] and any(selection[:2])) if k.startswith("span") else any(selection[:3])
                expected = (edges[:3] if large else []) + (edges[3:] if selection[3] else [])
                np.testing.assert_array_equal(subset,encode(expected))


def test_within_fragment_support_not_vacuous():
    g = np.zeros(4,np.int64)
    a = Product(g,g,np.array([1,2,3]))
    add = np.array([6,7])
    prior = {k:add[:1] if k=="direct" else add[:0] for k in p.SOURCES}
    idx,owner,bits,hits = p.screen(a,add,prior)
    assert bits.tolist()==[17] and idx.tolist()==[0,0]


def test_shared_keys_and_unassessed():
    sp = np.arange(5)
    ref = Reference("SwissTrees",[(0,0,1,True,False),(1,1,0,True,False),(2,3,0,False,False)],sp)
    vgnc = Reference("VGNC",[(0,0,1,True,False)],sp)
    vgnc.vgnc = {0:"g",1:"g",3:"h"}
    for t in (0,1,3):
        vgnc.species_labels[t] = {"g","h"}
    calls = np.array([1,3,19])
    labels,summary = outcome_tables([ref,vgnc],calls,np.array([0,0,1]),np.array([17,0]),np.array([0,1]))
    assert [sum(v[k] for v in labels) for k in ("tp","fp")]==[3,2]
    assert sum(v["scored"] for v in summary)==4
    assert sum(v["unassessed"] for v in summary)==2
