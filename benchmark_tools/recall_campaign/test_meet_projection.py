import numpy as np
import pytest

import meet_projection as p
from test_closure_verify import balanced


@pytest.mark.parametrize("seed",range(6))
def test_selecting_components(seed):
    rng = np.random.default_rng(seed)
    n = 16
    sp = rng.permutation(np.arange(n,dtype=np.int32)%4)
    g = rng.integers(0,10,size=n,dtype=np.int32)
    guide = balanced()
    ix = p.m.c.indexing(sp,guide)
    x,y = np.nonzero(np.triu(sp[:,None]!=sp,1))
    pool = x*n+y
    selectors = [pool[rng.random(len(x))<.2] for _ in range(2)]
    labels = p.m.grouped(ix,[p.m.c.represent(ix,sp,guide,k)[0] for k in selectors],[0,1])
    empty = pool[:0]
    block,size,extra,limit = p.m.summarize(ix,labels,g,empty,4)
    assert limit.all() and size.sum()==n
    take = p.m.c.available(ix,labels,sp,guide,x,y)
    for use in (extra>0,extra<0,(extra>0)&(block%2==0)):
        add = p.validate(ix,labels,block,sp,guide,g,empty,extra,use)
        assert np.array_equal(add,pool[take&use[block[x]]])
    with pytest.raises(ValueError):
        p.enumerate_cross(ix,labels,block,extra>0,int(extra.sum())+1)


def test_vetoes_reject_whole_join():
    g = np.array([0,0,1,1,2,3,3])
    sp = np.array([0,1,1,2,1,2,0])
    block = np.array([0,0,0,0,4,4,4])
    use = np.isin(np.arange(7),[0,4])
    anchors = np.array([2,10,33])
    veto = p.guards(g,block,sp,g,anchors,use)
    assert np.array_equal(veto["roots"],use)
    assert list(np.flatnonzero(veto["disjoint"]))==[4]
    assert list(np.flatnonzero(veto["covered"]))==[0]
    assert not veto["all"].any()


def test_roster_limits_and_rigor():
    rows = [dict(rule=".".join(rule),endpoint=ep,calls=45,max_gain=.002,scope="limited")
            for rule in p.m.ROSTER for ep in p.ENDPOINTS]
    assert len(p.eligibility(rows))==39
    rows[0]["calls"] = p.LIMIT+1
    assert len(p.eligibility(rows))==38
    with pytest.raises(ValueError):
        p.eligibility(rows[:-1])
