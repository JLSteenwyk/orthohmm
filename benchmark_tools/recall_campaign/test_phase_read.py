from itertools import combinations

import numpy as np
import pytest

from family_exchange import fingerprint
import phase_score as study
import phase_tracks as model
import phase_read as checker
from reference import Reference
from scores import Outcome


def test_scope_and_outcome():
    old = np.array([0,1,0,1,1,0,2,2,2,2,2,2])
    new = np.array([0,1,0,1,0,1,2,3,2,3,2,3])
    sp = np.repeat(np.arange(6),2)
    n = len(sp)
    ref = Reference("TreeFam-A",[(0,a,b,new[a]==new[b],False)
                                  for a,b in combinations(range(n),2)],sp)
    baseline = Outcome(ref,groups=old)
    allowed = np.array([1,2*n+2])
    caps = {z:study.limit(ref,old,baseline,allowed,z) for z in (False,True)}
    two = np.r_[new[:6],old[6:]]
    result = list(study.solution(ref,baseline,{"exchange":two,"both":new},caps))
    assert result[0][1].summary==caps[False].summary
    assert result[1][1].summary==caps[True].summary
    assert caps[False].summary["fp"]>0 and not caps[True].summary["fp"]
    assert result[1][2]["scored_added"]==4
    assert result[1][2]["scored_lost"]==10
    with pytest.raises(ValueError,match="optimistic"):
        list(study.solution(ref,baseline,{"exchange":new},caps))
    a,b,c = study.budget(old,new,sp)
    assert c["cross_pairs"]==(4,10)
    assert c["all_pairs"]==(4,13)
    assert b["groups"]-a["groups"]==1


@pytest.mark.parametrize("seed",range(15))
def test_readback(seed):
    rng = np.random.default_rng(seed)
    sp = np.repeat(np.arange(7),2)
    n = len(sp)
    g = rng.integers(0,4,size=n)
    top = np.full((n,7),-1,np.int32)
    for u,v in combinations(range(7),2):
        for j in (0,1):
            if seed%2 and rng.random()>.65:
                continue
            a,b = 2*u+j,2*v+j
            top[a,v],top[b,u]=b,a
    edges = model.contacts(top,int((top>=0).sum())//2)
    data,_ = model.describe(g,sp,edges)
    test,keys = checker.restore(g,sp,edges,fingerprint(top))
    assert np.array_equal(top,test)
    checker.verify_shapes(g,sp,keys,data["context"])
    cells = checker.inspect(g,sp,top,data)
    for label,take in model.picks(n,data["context"],data["decisions"]):
        choice,actual = checker.reconstruct(g,cells,label)
        assert np.array_equal(choice,take)
        assert np.array_equal(actual,model.apply(g,data,take))
    with pytest.raises(ValueError,match="fingerprint"):
        checker.restore(g,sp,edges,"a"*64)
    with pytest.raises(ValueError,match="Context disagreement"):
        checker.verify_shapes(g,sp,keys,np.array([-1]))


def test_broad_taxa():
    g = np.array([0,0,0,1,1,1,2,2,2,2,2,2])
    sp = np.array([0,1,64,0,1,64,1,1,1,2,2,65])
    checker.verify_shapes(g,sp,np.array([1,2,26]),np.array([1]))
    with pytest.raises(ValueError):
        checker.verify_shapes(g,sp,np.array([1,2,26]),np.array([1,2]))
