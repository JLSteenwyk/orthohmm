"""Guard calibration of alternative tree and third-taxon evidence."""
from types import SimpleNamespace

import numpy as np
import pytest
import reroot_guard as guard

from witnesses import supported, vetoes, accept
from screen_combine import install,partition,split_labels
from guide_repair import distances,infer
from screen_coherent import policies
from reference import packed
from orthohmm.phylogeny import PhylogenyConfigurationError


def test_disjoint_best_hits_introduce_witness_only_for_reciprocals():
    sp=np.array([0,1,2,2,3,3])
    w=np.array([[-1,1,2,4],[0,-1,3,4],[0,-1,-1,-1],[-1,1,-1,-1],[-1]*4,[-1]*4])
    f=np.where(w>=0,3.,0.)
    keys=packed(np.array([0]),np.array([1]),6)
    cnt,best=supported(keys,sp,f,.5*f,w)
    assert np.all(cnt==[1,1,1,0]) and np.all(best==[2,.5,3])
    assert dict(vetoes(cnt,best,np.array([False])))["double_15_1"].all()
    assert not dict(accept(cnt,best,np.array([True])))["specific_5_parallel"].any()
    w[3,1]=-1
    cnt,_=supported(keys,sp,f,.5*f,w)
    assert np.all(cnt==[1,1,0,0])
    w[3,1]=1
    cnt,_=supported(keys,sp,f,f,w)
    assert not cnt.any()


def test_length_screen_has_unique_parameter_names():
    variants=list(policies())
    assert len({r.name for r,_ in variants})==len(variants)==72


def test_midpoint_must_return_every_gene(monkeypatch):
    def mock(*args):
        return SimpleNamespace(root_groups=[("a","b")] if args[-1]!="control" else [("a","b","c")])
    monkeypatch.setattr(guard,"original",mock)
    args=("fam","",("a","b","c"),None,None,None,None)
    assert guard.guarded(*args,"midpoint").root_groups==[("a","b","c")]
    with pytest.raises(ValueError,match="Unexpected loss"):
        guard.guarded(*args,"species_midpoint")


def test_unresolved_minvariance_fallback_is_not_global(monkeypatch):
    def mock(*args):
        if args[-1]=="control":
            return "ok"
        raise PhylogenyConfigurationError("Tree has no eligible edge on which to root.")
    monkeypatch.setattr(guard,"original",mock)
    args=("fam","",("a","b","c"),None,None,None,None)
    assert guard.guarded(*args,"min_variance")=="ok"
    with pytest.raises(PhylogenyConfigurationError):
        guard.guarded(*args,"midpoint")


def test_guide_tree_overlap_blocks_cross_copy_pairs():
    a=np.arange(4)
    sp=np.array([0,1,0,1])
    for method in ("direct","diffusion"):
        s=distances(a,a,np.array([1,2,3,0]),np.array([4.,1.,5.,2.]),method)
        data=list(infer(a,sp,s))
        assert sorted(np.concatenate([r[0] for r in data]))==[1,11]
        assert not list(infer(a,sp,np.zeros_like(s)))


def test_separate_joined_and_split_groups_have_unique_ids():
    b=np.array([0,1,2,2,3,3])
    g,mask=install(b,[(0,1)])
    t=np.arange(6)
    p=partition(g,mask,split_labels(b,t),t)
    assert p[0]==p[1] and len(set(p))==5
    with pytest.raises(AssertionError):
        install(b,[(0,2)])
