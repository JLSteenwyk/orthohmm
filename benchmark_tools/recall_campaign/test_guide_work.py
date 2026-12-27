from itertools import combinations

import numpy as np
import pytest

from common import HERE,digest
import guide_work as g
import test_ancestral_bridges as model


def test_protocol():
    assert digest(HERE/"SINGLE_GUIDE_COST.md")==g.LOCK


def random_case(seed):
    rng = np.random.default_rng(seed)
    n = int(rng.integers(3,50))
    sp = rng.integers(min(6,n),size=n)
    def sample(x, y):
        ok = [(i,j) for i,j in combinations(range(n),2) if y[i]==y[j] and sp[i]!=sp[j]]
        keys = np.array([i*n+j for i,j in ok if rng.random()<.7],np.int64)
        return g.Product(x,y,keys)
    ag = np.arange(n) if seed%3==0 else rng.integers(n,size=n)
    acan = ag if seed%2==0 else rng.integers(n,size=n)
    bcan = rng.integers(max(1,n//6),size=n)
    bg = bcan if seed%2==0 else np.unique(2*bcan+rng.integers(2,size=n),return_inverse=True)[1]
    return sample(acan,ag),sample(bcan,bg),sp


@pytest.mark.parametrize("seed",range(12))
def test_exact_grid(seed):
    for replica in range(20):
        a,b,sp = random_case(seed*20+replica)
        p = g.prior(a,b.candidate,sp)
        old,calls,note = g.execute(a,b,sp,p)
        assert note["changed"]>=note["intact"]>=note["possible"]>=note["blocks_accepted"]
        assert set(a.pairs)<=set(calls)
        assert not g.fracture(a.groups,old).any()
        workloads = list(g.workloads(a,b.candidate,sp,sp+1,p))
        for k in ("trees","genes","possible_pairs","residues","largest"):
            assert all(r[k]<=l[k] for l,r in zip(workloads[1:],workloads[2:]))


def test_identity_and_zero():
    _,_,a,b,sp,primary = model.case()
    prior = g.prior(a,b.candidate,sp)
    assert prior.fresh.all() and prior.possible.all()
    _,calls,_ = g.execute(a,b,sp,prior)
    assert calls.tolist()==b.pairs.tolist()
    stock = g.prior(b,b.candidate,sp)
    assert not stock.changed.any()
    assert np.array_equal(g.execute(b,b,sp,stock)[1],b.pairs)
    with pytest.raises(ValueError,match="Incomplete"):
        g.work(b.candidate,np.ones(len(sp)),np.arange(len(sp))>0,5)


def test_bad_taxon_id():
    _,_,a,b,sp,_=model.case()
    sp[3]=4
    plan=g.prior(a,b.candidate,sp)
    with pytest.raises(ValueError,match="Invalid membership"):
        g.execute(a,b,sp,plan)


def test_vacancy():
    rng = np.random.default_rng(61925)
    for i in range(100):
        n = int(rng.integers(1,60))
        sp = rng.integers(8,size=n)
        slots = rng.random((n,8))<.8
        expected = any(sp[x]!=sp[y] and not slots[x,sp[y]] and not slots[y,sp[x]]
                       for x,y in combinations(range(n),2))
        assert g.mutually_open(np.arange(n),sp,slots)==expected


def test_chain_and_cycle():
    x = np.array([0,1,2,1,4,5,6,7,8,9])
    y = np.array([1,2,0,3,5,0,7,8,9,10])
    assert g.digraph_core(x,y,12).tolist()==[True]*3+[False]*9
    # Vertices in paths between directed cycles must also survive.
    x = np.r_[x,3,10]
    y = np.r_[y,6,9]
    assert set(np.flatnonzero(g.digraph_core(x,y,12)))=={0,1,2,3,6,7,8,9,10}


def test_collision_after_sixty_four_taxa():
    n = 100
    sp = np.arange(n)
    sp[:4]=[0,0,64,65]
    group = np.arange(n)
    group[1] = 0
    a = g.Product(group.copy(),group,np.empty(0,np.int64))
    family = np.arange(n)
    family[:4] = 0
    p = g.prior(a,family,sp)
    h = np.array([0,1,2,3,3,0])
    t = np.array([2,0,1,0,1,1])
    trees,meta = g.before_bridges(a,family,sp,(h,t),p.fresh)
    assert meta["core"]==2
    assert trees.sum()==4
    sp[2]=0
    trees,meta = g.before_bridges(a,family,sp,(h,t),p.fresh)
    assert meta["core"]==0
    assert not trees.any()


def test_scope_rejects_fractured_donor():
    _,_,a,b,sp,_=model.case()
    b.candidate[0]=1
    plan=g.prior(a,b.candidate,sp)
    assert not plan.whole.any()
    with pytest.raises(ValueError,match="bridge"):
        g.execute(a,b,sp,plan)
