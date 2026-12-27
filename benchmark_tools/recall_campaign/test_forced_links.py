from itertools import combinations

import numpy as np
import pytest

import forced_links as f
from test_closure_verify import balanced


def graph(sp,keys):
    lca = balanced()
    full,atom,tree,node = f.cl.complete(sp,lca,np.array(keys,np.int64),len(sp)**2)
    model = f.layout(sp,lca,dict(atoms=atom,tree=tree,node=node))
    return model,full


def assert_exact(sp,model,full,keys):
    data,_ = f.proposals(model,np.zeros(len(sp),bool),np.asarray(keys,np.int64))
    raw = f.expand(model,data)
    start = np.r_[0,np.cumsum(data["implied"])]
    added = {}
    n = len(sp)
    for i,(a,b) in enumerate(zip(data["x"],data["y"])):
        encoded = model.atom[a],model.atom[b]
        assert encoded not in added
        added[encoded] = frozenset(raw[start[i]:start[i+1]])
    # Explicitly try *every* possible single original contact, not only the lowest.
    split = {}
    for k in keys:
        a,b = divmod(k,n)
        label = tuple(sorted((model.atom[a],model.atom[b])))
        split.setdefault(label,[]).append(k)
    for label,choices in split.items():
        results = set()
        for one in choices:
            current = np.sort(np.r_[full,one])
            changed,_,_,_ = f.cl.complete(sp,model.lca,current,n*n)
            diff = frozenset(changed)-frozenset(full)
            if set(choices)<=diff:
                results.add(diff)
        assert len(results)<=1
        if results:
            assert added.pop(label)==next(iter(results))
        else:
            assert label not in added
    assert not added


@pytest.mark.parametrize("seed",range(7))
def test_challenge_random_partial_graph(seed):
    rng = np.random.default_rng(seed)
    n = 13
    sp = rng.permutation(np.arange(n,dtype=np.int32)%4)
    possible = np.array([x*n+y for x,y in combinations(range(n),2) if sp[x]!=sp[y]])
    model,full = graph(sp,possible[rng.random(len(possible))<.093])
    cross = possible[model.atom[possible//n]!=model.atom[possible%n]]
    for density in (.07,.35,1.):
        assert_exact(sp,model,full,cross[rng.random(len(cross))<density])
    for one in cross:
        assert_exact(sp,model,full,[one])


def test_grafted_ancestors_and_disagreements():
    # Two original pairs spanning the root (0-2;1-3). Both lower
    # splits have alternative direct links; neither implies the other.
    sp = np.arange(4,dtype=np.int32)
    model,_ = graph(sp,[2,7])
    dirty = np.zeros(4,bool)
    a,stats = f.proposals(model,dirty,np.array([1,11]))
    assert stats["component_pairs"]==1 and stats["coherent"]==0
    b,_ = f.proposals(model,dirty,np.array([1]))
    assert sorted(f.expand(model,b))==[1,3,6]
    c,_ = f.proposals(model,dirty,np.array([1,3,6]))
    assert np.array_equal(f.expand(model,b),f.expand(model,c))
    with pytest.raises(ValueError):
        f.proposals(model,dirty,np.array([1,1]))
