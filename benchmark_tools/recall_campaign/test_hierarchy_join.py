import numpy as np

import hierarchy_join as j


def test_intact_and_majority():
    g = np.array([0,0,0,1],np.int32)
    sp = np.arange(4,dtype=np.int32)
    size,_,single,masks = j.ti.composition(g,sp)
    z = dict(a=np.array([0,0]),b=np.array([1,3]),size_a=np.array([1,2]),size_b=np.array([1,1]),
             lineage=np.array([0,0,2,0]),gap=np.array([.4,.5]),floor=np.array([.4,.4]),
             affinity=np.array([2.,2.]))
    f = j.features(g,size,single==1,z)
    assert f["key"].tolist()==[3,7]
    assert f["majority"].all() and not f["intact"].any()
    agree = j.agree(f,f)
    assert all(np.array_equal(f[k],agree[k]) for k in f)
    offers = dict(j.phases(agree))
    assert len(offers)==12 and len(offers["any.intact"])==0
    groups,extra,joins = j.selected(g,masks,size,f["key"],offers["floor.majority"])
    assert len(set(groups))==1 and joins==1
    assert extra.tolist()==[3,7]


def test_protect_joined_species_even_without_direct_conflict():
    sp = np.array([0,1,0],np.int32)
    g = np.arange(3,dtype=np.int32)
    size,_,_,masks = j.ti.composition(g,sp)
    new,extra,count = j.selected(g,masks,size,np.array([1,5]),np.arange(2))
    assert count==1 and extra.tolist()==[1] and new[1]!=new[2]
