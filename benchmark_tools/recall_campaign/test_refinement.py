from io import StringIO
from types import SimpleNamespace

import numpy as np
from Bio import Phylo
import pytest

from scope import composition
from bridge import direct, merge, Join, unite
from graft import locations, ancestral_table
from screen_graft import plus
from partition import hierarchy, apply, Split, cuts
from conflicts import discordance, flagged, Veto
from screen_conflicts import remove
from score_shadow import dimensions
from screen_report import accept
from scores import Outcome
from reference import Reference


def test_composition_bit_boundaries_and_empty_bins():
    s,p,c,m=composition(np.array([2,2,0,0,0]),np.array([72,1,63,5,63]))
    assert s.tolist()==[3,0,2] and p.tolist()==[2,0,2]
    assert c.tolist()==[2,0,1] and m.tolist()==[[(1<<63)+32,0],[0,0],[2,256]]


def test_contradicted_direction_is_not_a_bridge():
    sp=np.array([0,1,2,3,2],np.int32)
    g=np.array([0,0,1,2,3],np.int32)
    size,_,_,m=composition(g,sp)
    hits=tuple(map(np.array,([0,2,1,3,0,4],[2,0,3,1,4,0],[1.,1.,1.,1.,.8,.8])))
    data=direct(g,g,sp,hits)
    assert data["y"].tolist()==[2,3] and data["reciprocal"].all()
    out,mask,pairs,delta=merge(g,m,size,data,Join("x",False))
    assert out.tolist()==[0,0,0,0,3] and mask.sum()==4 and pairs==5 and delta==2
    assert merge(g,m,size,data,Join("x",support=2))[2:]==(0,0)


def test_consistent_internal_locations_and_unconstrained_comparison():
    g=np.array([0,0,1,1],np.int32)
    sp=np.array([0,1,2,3],np.int32)
    size,_,_,mask=composition(g,sp)
    a,b=np.array([0]),np.array([1])
    for newick,pairs in (("((a,b),(c,d));",4),("((a,c),(b,d));",0)):
        tree=Phylo.read(StringIO(newick),"newick")
        tab=ancestral_table(tree,dict(enumerate("abcd")))
        loc=locations(g,sp,len(size),tab)
        assert unite(a,b,size,mask,False,loc,tab,10)[-1]==pairs
        assert unite(a,b,size,mask,False,None,None,3)[-1]==0
        assert unite(a,b,size,mask,False)[-1]==4
        with pytest.raises(ValueError):
            ancestral_table(tree,dict(enumerate("abce")))


def test_clade_graft_does_not_reopen_excluded_intrafamily_paralog():
    r=Reference("SwissTrees",[("A",0,1,False,False),("A",0,2,True,False)],np.array([0,1,2]))
    original=Outcome(r,pairs=np.array([],np.int64))
    new=plus(r,original,np.array([0,0,1]),np.zeros(3),np.ones(3,bool))
    assert new.pred.tolist()==[False,True]


def test_linkage_recovers_sisters_and_separates_paralogs():
    sp=np.array([0,1,0,1],np.int32)
    q,t=np.triu_indices(4,1)
    g=np.zeros(4,np.int32)
    for base in (g,np.arange(4)):
        for x,y in ((q,t),(t,q)):
            tree=hierarchy(g,base,sp,(x,y,np.array([4.,2.,1.,1.,2.,4.])))
            assert apply(base,tree,Split("test")).tolist()==[8,8,9,9]
            assert np.unique(apply(base,tree,Split("test",shared=3))).size==1
            assert np.array_equal(apply(base,tree,Split("old",False,False)),base)


def test_internal_cut_below_root_and_empty():
    x,y=np.array([0,2]),np.array([1,3])
    flags=np.array([True,False])
    assert len(set(cuts(3,x,y,flags,True)))==3
    assert len(set(cuts(3,x,y,flags,False)))==1
    assert len(cuts(0,x[:0],y[:0],flags[:0],True))==0


def test_rival_filter_checks_each_direction():
    sp=np.array([0,1,0,1])
    g=np.arange(4)
    hits=tuple(map(np.array,([0,1,2,3,0],[3,2,1,0,1],[2.,2.,2.,2.,1.])))
    keys=np.array([1,3,6])
    data=discordance(keys,g,sp,hits)
    assert data["score"].tolist()==[[1,0],[2,2],[2,2]]
    assert flagged(data,np.zeros(3,bool),Veto("both",rbh=2)).tolist()==[True,False,False]
    assert not flagged(data,np.zeros(3,bool),Veto("both",measured=True)).any()
    r=Reference("SwissTrees",[(0,0,1,False,False),(0,0,3,True,False)],sp)
    out=remove(r,Outcome(r,pairs=keys),keys[:1])
    assert out.tp.tolist()==[False,True] and len(out.fp)==0


def test_shadow_cannot_change_assigned_calls():
    sp=SimpleNamespace(sp=np.array([0,1,2]))
    v=dimensions(sp,np.array([0,0,1]),np.arange(3),{"family":np.array([0,0,-1])})
    assert v[-1][1] and v[1][1]==2
    with pytest.raises(ValueError):
        dimensions(sp,np.array([0,0,1]),np.array([0,1,1]),{"family":np.array([0,0,-1])})


def test_zero_tolerance_comparison():
    from panel import ENDPOINTS
    control=dict.fromkeys(ENDPOINTS,(.7,.5,.58))
    after=dict.fromkeys(ENDPOINTS,(.7,.6,.64))
    after["VGNC"]=.7-1e-15,.6,.64
    report=accept(control,after)
    assert report["substantive"] and report["f1_gate"] and not report["precision_gate"]
