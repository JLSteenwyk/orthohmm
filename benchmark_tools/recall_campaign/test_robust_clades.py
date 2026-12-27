from itertools import product

import numpy as np
import pytest
import robust_clades as r
from test_closure_verify import balanced


def check(ix,sp,guide,basis,proposals):
    observed = r.represent(ix,basis,proposals)
    x,y = np.divmod(proposals,len(sp))
    def direct(omit):
        keep = np.r_[basis,proposals[~omit]]
        return r.c.represent(ix,sp,guide,keep)[0]
    all_ = direct(np.zeros(len(proposals),bool))
    for j in (0,1):
        expect = all_
        omit = ([np.arange(len(x))==i for i in range(len(x))] if not j else
                [(x==i)|(y==i) for i in np.unique(np.r_[x,y])])
        for mask in omit:
            expect = r.m.intersect(ix,expect,direct(mask))
        assert np.array_equal(expect,observed[j])


def test_every_four_gene_case():
    sp = np.array([2,1,0,3],np.int32)
    guide = balanced()
    ix = r.c.indexing(sp,guide)
    x,y = np.triu_indices(4,1)
    keys = 4*x+y
    for tag in product(range(3),repeat=len(keys)):
        tag = np.array(tag)
        check(ix,sp,guide,keys[tag==1],keys[tag==2])


@pytest.mark.parametrize("seed",range(20))
def test_branched_and_duplicated(seed):
    rng = np.random.default_rng(seed)
    sp = rng.permutation(np.arange(15,dtype=np.int32)%4)
    guide = balanced()
    ix = r.c.indexing(sp,guide)
    x,y = np.nonzero(np.triu(sp[:,None]!=sp,1))
    keys = 15*x+y
    for p in (.08,.3,.6):
        q = rng.random(len(x))
        check(ix,sp,guide,keys[q<.05],keys[(q>=.05)&(q<p)])


def test_shared_endpoint_can_break_an_edge_robust_cycle():
    sp = np.arange(4,dtype=np.int32)
    ix = r.c.indexing(sp,balanced())
    e,g = r.represent(ix,np.array([1]),np.array([2,6]))
    assert list(e[-4:])==[0,0,0,3]
    assert list(g[-4:])==[0,0,2,3]
    with pytest.raises(ValueError):
        r.represent(ix,np.array([1]),np.array([2,2]))


def test_representative_across_three_proxy_hops():
    par = np.array([3,1,5,4,5,5],np.int32)
    result = np.empty(3,np.int32)
    r.least(par,np.array([2,1,0],np.int32),result)
    assert list(result)==[0,1,0]
