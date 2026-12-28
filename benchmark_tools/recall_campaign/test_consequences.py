from itertools import combinations, product

import numpy as np
import pytest

from common import HERE, digest
import consequence_walks as explicit
import consequences as op
from family_exchange import Product
from test_donor_pruning import direct, topology


def verify(sp,lca,old,extra,seed,opposed):
    edge = lambda x:np.asarray(x,np.int64).reshape(-1,2)
    step,reason,veto = op.local(sp,lca,old,extra,seed,opposed)
    got = explicit.verify(np.array(sp),lca,edge(old[::-1]),edge(extra[::-1]),seed[::-1],opposed[::-1])
    for a,b in zip((step,reason,veto),got,strict=True):
        np.testing.assert_array_equal(a,b[::-1])
    assert np.array_equal(step==0,seed)
    for mask in (1,3):
        accepted = [e for j,e in enumerate(extra) if step[j]>=0 and not veto[j]&mask]
        result = direct(len(sp),old+accepted,sp,lca)
        assert not any(result[k] for k in accepted)
        if mask==3:
            assert not any(opposed[i] for i,e in enumerate(extra) if e in accepted)
    return step,reason


def exhaust(sp):
    lca = topology()
    n = len(sp)
    edges = [(x,y) for x,y in combinations(range(n),2) if sp[x]!=sp[y]]
    causes = set()
    total = 0
    for labels in product(range(3),repeat=len(edges)):
        old = [e for e,j in zip(edges,labels,strict=True) if j==1]
        choices = [e for e,j in zip(edges,labels,strict=True) if j==2]
        if any(c&1 for c in direct(n,old,sp,lca).values()):
            continue
        valid = []
        for subset in range(1<<len(choices)):
            part = [e for i,e in enumerate(choices) if subset>>i&1]
            flags = direct(n,old+part,sp,lca)
            if all(not flags[e] for e in part):
                valid.append(subset)
        if (1<<len(choices))-1 not in valid:
            continue
        for bits in range(1<<len(choices)):
            seeds = np.array([bits>>j&1 for j in range(len(choices))],bool)
            step,reason = verify(sp,lca,old,choices,seeds,(~seeds)&(np.arange(len(seeds))%2==0))
            proposed = sum(1<<j for j in range(len(choices)) if step[j]>=0)
            assert all(not proposed&~s for s in valid if not bits&~s)
            causes.update(reason.tolist())
            total += 1
    return causes,total


def test_consequences_follow_in_every_feasible_subset():
    assert digest(HERE/"SUPPORTED_COMPLETION.md")==op.LOCK
    codes,n = exhaust([0,1,2,3])
    assert n>100 and all(any(k&bit for k in codes) for bit in (1,2,4))


def test_repeated_species():
    assert exhaust([0,0,2,4])[1]>30


def test_opaque_old_path_not_a_seed():
    sp = [0,1,2,3]
    lca = topology()
    step,why = verify(sp,lca,[(0,1),(1,2)],[(0,2)],np.array([False]),np.array([False]))
    assert step[0]==-1 and why[0]==0
    with pytest.raises(ValueError,match="Old"):
        op.local(sp,lca,[(0,1),(1,2),(2,3)],[],np.zeros(0,bool),np.zeros(0,bool))
    with pytest.raises(ValueError,match="Upper"):
        op.local(sp,lca,[(0,1)],[(1,2)],np.zeros(1,bool),np.zeros(1,bool))


def test_split_order_and_veto():
    sp = np.arange(4)
    lca = topology()
    groups = sp.copy()
    a = Product(groups,groups,np.array([],np.int64))
    # A consistent upper square spanning the root of a,b versus c,d.
    universe = np.array([2,3,6,7])
    seed = np.array([[1,1,1,0],[1,0,1,0],[1,0,0,0]],bool)
    opposed = np.array([0,0,0,1],bool)
    sets,step,why,veto,history = op.compute(a,sp,lca,universe,seed,opposed)
    assert sets["structural"].tolist()==universe.tolist()
    assert step[0].tolist()==[0,0,0,1] and why[0,3]&2 and np.all(veto[0]==2)
    assert not len(sets["supported"]) and len(sets["dispersed"])==1
    assert sum(t["chosen"] for t in history)==int((step>=0).sum())
    got = explicit.replay(a,sp,lca,universe,seed,opposed)
    for x,y in zip(got,(step,why,veto),strict=True):
        np.testing.assert_array_equal(x,y)
    with pytest.raises(ValueError):
        op.compute(a,sp,lca,universe,seed,~opposed)
    with pytest.raises(ValueError):
        op.inventory(step,np.zeros_like(step),veto)
