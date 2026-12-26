import numpy as np

from lineage_comparison import nominations,rank


def test_missing_edge_support_and_weakest_member():
    v = np.array([True,True,False,False])
    z = dict(edge=np.array([1,1,4,4]),members=np.full(4,2),direct=v,rbh=v,block_rbh=v,
             raw=np.ones(4),centered=np.zeros(4),rivals=v,identity=np.ones(4),keys=np.arange(4),
             prior=v,local=np.ones(4),strict=v,site_pass=np.array([True,False,False,False]),
             block_direct=np.array([2,2,1,1]))
    rules = dict(nominations(z))
    assert len(rules)==72
    assert np.array_equal(rank(z),z["keys"])
    assert not rules["both:old:best"].any()
    assert rules["raw:sites:block"].sum()==1
    assert not rules["raw:all_sites:block"].any()
    assert rules["any:any:complete"].sum()==2
