from collections import Counter

import numpy as np
import pytest

import species_sync as sync


def oracle(sp, anchor, state):
    new = set()
    for x in range(len(sp)):
        for s in set(sp)-{sp[x]}:
            proposals = Counter(y for u,y in anchor if u == x and sp[y]==s)
            for u,z in state:
                if u==x:
                    proposals.update(y for v,y in state if v==z and sp[y]==s)
            for y,n in proposals.items():
                if n*2 > sum(proposals.values()) and (n>=2 or (x,y) in anchor):
                    new.add((x,y))
    return {(x,y) for x,y in new if (y,x) in new}


def matrix(sp, pairs):
    out = np.full((len(sp),sp.max()+1),-1,np.int32)
    for x,y in pairs:
        out[x,sp[y]] = y
    return out


def run(sp, edges, floor=0., take=None):
    u, v, w = (np.asarray(c) for c in zip(*edges)) if edges else (
        np.empty(0,np.int32),np.empty(0,np.int32),np.empty(0,float))
    if take is not None:
        inverse = np.argsort(take)
        sp, u, v = sp[take], inverse[u][::-1], inverse[v][::-1]
        w = w[::-1]
    h = sync.leaders(sp, (u, v, w))
    result = []
    for _, row in sync.synchronize(sp, h, floor):
        q,t = np.divmod(row["keys"],len(sp))
        if take is not None:
            q,t = take[q],take[t]
        result.append({tuple(sorted((a,b))):tuple(row[k][i] for k in row if k!="keys")
                       for i,(a,b) in enumerate(zip(q,t))})
    return result


def test_missing_copy_can_be_synchronized_with_two_witnesses_not_one():
    sp = np.arange(4,dtype=np.int32)
    first = [(i,j,1.) for i,j in [(0,2),(2,0),(1,2),(2,1)]]
    assert (0,1) not in run(sp,first)[1]
    second = first+[(i,j,1.) for i,j in [(0,3),(3,0),(1,3),(3,1)]]
    guess = run(sp,second)
    assert (0,1) not in guess[0]
    assert guess[1][0,1] == (False,2,2,2,2)
    assert guess[2][0,1] == (False,2,2,2,2)


def test_ambiguity_and_score_margin():
    sp = np.array([0,1,1],np.int32)
    e = [(0,1,10.),(1,0,10.),(2,0,10.)]
    assert not any(run(sp,e+[(0,2,10.)]))
    assert not any(run(sp,e+[(0,2,9.)],.15))
    assert (0,1) in run(sp,e+[(0,2,9.)])[0]
    assert not any(run(sp, []))
    assert not any(run(np.array([0],np.int32),[]))


def test_majority_both_sides_required_and_no_self_confirmation():
    sp = np.array([0,1,1,2,3],np.int32)
    # The original vote for 0-1 ties one intermediate vote for 0-2.
    undirected = [(0,1),(0,3),(3,2)]
    e = [(x,y,1.) for p in undirected for x,y in (p,p[::-1])]
    got = run(sp,e)
    assert (0,1) in got[0] and (0,1) not in got[1] and (0,2) not in got[1]
    assert (0,2) in run(sp,e+[(0,4,1.),(4,0,1.),(2,4,1.),(4,2,1.)])[1]


@pytest.mark.parametrize("seed", range(5))
def test_unordered_sparse_against_exhaustive(seed):
    rng = np.random.default_rng(seed)
    sp = rng.permutation(np.arange(36,dtype=np.int32)%7)
    a,b = np.nonzero(rng.random((len(sp),len(sp)))<.4)
    edges = list(zip(a,b,rng.integers(1,13,len(a)).astype(float)))
    found = run(sp,edges)
    assert run(sp,edges,take=rng.permutation(len(sp))) == found
    original = set(found[0]) | {(y,x) for x,y in found[0]}
    prior = original
    for i in (1,2):
        matches = oracle(sp,original,prior)
        assert matches == set(found[i]) | {(y,x) for x,y in found[i]}
        prior = matches


def test_rejects_asymmetry():
    sp = np.array([0,1],np.int32)
    a = matrix(sp,[(0,1)])
    with pytest.raises(ValueError,match="bijection"):
        sync.encode(sp,a,a,a,0)
