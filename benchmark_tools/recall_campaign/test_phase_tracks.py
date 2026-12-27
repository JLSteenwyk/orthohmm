from itertools import combinations, product

import numpy as np
import pytest

from common import HERE,digest,equivalent
import phase_tracks as m


def test_registration():
    assert digest(HERE/"COPY_PHASE.md")==m.LOCK


def pairs(d):
    return [(x,y) for x,y in combinations(range(d),2) if x%2==y%2]


def choices(a,b):
    connections = list(product(a,b))
    return [[]]+[[e] for e in connections]+[connections[::3],connections[1:3]]


def exact(by,edges):
    genes = sorted(v for r in by.values() for v in r)
    for values in product((0,1),repeat=len(genes)-1):
        assignment = dict(zip(genes,(0,*values)))
        if (any(len({assignment[v] for v in r})<len(r) for r in by.values())
                or any(assignment[a]!=assignment[b] for a,b in edges)):
            continue
        yield sorted(x for x in genes if not assignment[x])


def test_all_doublets():
    by = {j:(2*j,2*j+1) for j in range(3)}
    panels=0
    for matches in product(*(choices(x,y) for x,y in combinations(by.values(),2))):
        panels+=1
        edges=sum(matches,[])
        flag,level,first = m.assignment(by,edges)
        solutions = list(exact(by,edges))
        if len(solutions)!=1:
            assert not level and not first
        else:
            assert first==solutions[0]
            assert level==1+int(all(matches))+int(min(map(len,matches))==2)
            if level>=2:
                for i in range(3):
                    kept={j:genes for j,genes in by.items() if j!=i}
                    links=[(x,y) for x,y in edges if x not in by[i] and y not in by[i]]
                    assert len(list(exact(kept,links)))==1
    assert panels==343


def test_singleton_support_and_contradictions():
    by = {0:(0,1),1:(2,3),2:(4,5),3:(6,),4:(7,)}
    contacts = pairs(6)
    assert m.assignment(by,contacts)==("unsupported",0,[])
    assert m.assignment(by,contacts+[(0,6),(1,7)])==("connected",1,[0,2,4,6])
    good = contacts+[(0,6),(2,6),(1,7),(3,7)]
    assert m.assignment(by,good)==("exchange",3,[0,2,4,6])
    assert m.assignment(by,good+[(6,7)])==("contradiction",0,[])
    for i in range(3):
        kept={j:genes for j,genes in by.items() if j!=i}
        links=[(x,y) for x,y in good if x not in by[i] and y not in by[i]]
        assert len(list(exact(kept,links)))==1


def test_bottleneck():
    # A graph with two internally cyclic parts sharing a cut vertex.
    case = {(0,1):2,(1,2):2,(0,2):2,(2,3):2,(2,4):2,(3,4):2}
    assert m.connectivity(set(range(5)),case,2)==1
    case[0,4]=1
    assert m.connectivity(set(range(5)),case,1)==2
    assert m.connectivity(set(range(5)),case,2)==1


def test_pair_and_single_group():
    sp = np.repeat(np.arange(6),2)
    g = np.array([0,1,0,1,1,0]+[2]*6)
    held = np.array([0,1]*6)+np.repeat([0,2],6)
    a,b = np.array(pairs(6)+[(i+6,j+6) for i,j in pairs(6)]).T
    top = np.full((len(g),6),-1,np.int32)
    top[a,sp[b]],top[b,sp[a]]=b,a
    links = m.contacts(top,len(a))
    plan,counts = m.describe(g,sp,links)
    assert counts["split_exchange"]==counts["exchange_exchange"]==1
    picks = dict(m.picks(len(g),plan["context"],plan["decisions"]))
    assert np.array_equal(picks["both"],[0,1])
    assert equivalent(m.apply(g,plan,picks["both"]),held)
    assert equivalent(m.apply(g,plan,picks["exchange"]),np.r_[held[:6],g[6:]])
    assert equivalent(m.apply(g,plan,picks["split"]),np.r_[g[:6],held[6:]])
    for seed in range(5):
        order = np.random.default_rng(seed).permutation(len(g))
        x,y = order[a],order[b]
        sample = np.minimum(x,y)*len(g)+np.maximum(x,y)
        perm = np.argsort(order)
        p,_ = m.describe(g[perm],sp[perm],sample)
        assert equivalent(m.apply(g[perm],p,picks["both"])[order],held)


def test_none_and_ambiguous_joins():
    k = np.array([0,1,2,5,15])
    a = np.array([[3,0],[3,2],[3,2],[3,0],[3,0]])
    cases = dict(m.picks(4,k,a))
    assert cases["both"].tolist()==[0,3,4]
    assert not len(cases["exchange"])
    a[1,1]=3
    cases = dict(m.picks(4,k,a))
    assert cases["both"].tolist()==[1,4]
    assert not len(m.contacts(np.full((5,2),-1),0))
    plan,stats=m.describe(np.arange(4),np.arange(4),np.empty(0,np.int64))
    assert not stats["contexts"] and not any(len(t) for _,t in m.picks(4,plan["context"],plan["decisions"]))
    with pytest.raises(ValueError):
        m.assignment({0:(0,),1:(1,2)},[])
