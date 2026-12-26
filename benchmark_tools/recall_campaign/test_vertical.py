import numpy as np
import pytest

import ancestral
import backbone
import vertical
from candidate import extra_pairs
from dev_channels import support
from marker_ceiling import components
from refit import labels
from screen_refit import votes
from scope import composition


def test_pair_expansion_respects_ancestral_boundaries():
    old=np.array([0,1,1,2])
    sp=np.array([0,1,2,3])
    group=np.array([0,0,0,2])
    pairs=extra_pairs(4,old,group,sp,np.array([2,1,0]))
    assert sorted(pairs)==[1,2]
    with pytest.raises(ValueError):
        extra_pairs(4,old,group,np.array([1,1,2,3]),np.arange(4))


def test_species_postorder_keeps_nested_speciations_and_separates_copies():
    sp=np.array([0,1,0,1,2])
    lca=np.array([[0,3,4],[3,1,4],[4,4,2]])
    a,b=np.array([0,2,0,2]),np.array([1,3,4,4])
    w=np.array([[4.,.5,0,0,0,4],[3,.5,0,0,0,3],[2,.5,0,0,0,2],[1.5,.5,0,0,0,1.5]])
    g,nodes=vertical.stem(sp,np.arange(5),a,b,w,lca)
    group,pairs,_=vertical.infer(5,g,nodes,vertical.Lineage("simple"))
    assert list(group)==[0,0,2,2,0]
    assert list(pairs)==[1,4,9,13]
    # Siblings supported more strongly within their clade share the outgroup;
    # no new calls between the sibling groups themselves.
    local=np.array([0]),np.array([2]),np.array([4.])
    group,pairs,added=vertical.infer(5,g,nodes,vertical.Lineage("multi",duplicate=1.),local)
    assert added==1 and len(set(group))==1
    assert list(pairs)==[1,4,9,13,14,19]


def test_markers_do_not_use_duplicated_sequences_as_unique_anchors():
    species=np.array([0,1,2,3,3])
    data=[[0,1],[2,3],[0,2,3,4]]
    assert list(components(data,species))==[0,0,2,2]
    assert support(np.array([0,0,1,1,2]),species,list("abcde"),np.full(5,50))==2
    s=np.array([0,1,2,3,4,5,6,7])
    assert support(np.array([0,0,0,0,0,0,1,1]),s,list("abcdefgh"),np.full(8,50))==0


def test_ancestral_competition_uses_best_distinct_group():
    g=np.array([0,1,1,2])
    x=np.array([0,0,0])
    y=np.array([1,2,3])
    s=np.array([2.,4.,1.])
    best,second,target=ancestral.outside(4,x,y,s,g)
    assert (best[0],second[0],target[0])==(4.,1.,2)
    roots=ancestral.join(np.array([0,1]),np.array([1,2]),np.array([1,2,1]),True,10)
    assert list(roots)==[1,1,2]


def test_backbone_requires_multiple_shared_taxa():
    g=np.zeros(7,np.int32)
    sp=np.array([0,1,2,0,1,3,1])
    comp=np.array([0,0,0,3,3,3,3])
    anchor,shared,taxa,size=backbone.cores(g,sp,comp)
    assert set(anchor)=={3}
    assert shared[0]==2 and shared[3]==0
    assert taxa[3]==3 and size[3]==4


def test_refit_respects_full_family_and_taxon_masks():
    g=np.array([0,0,1,2,2,2])
    sp=np.array([0,1,2,0,1,2])
    group,clusters,masks=labels(g,sp)
    assert list(group)==[0] and list(clusters[0])==[0,1]
    size,rich,peak,masks=composition(g,sp)
    evidence=dict(source=np.array([0,0]),target=np.array([2,5]),score=np.array([2.,3.]),
                  length=np.ones(2),global_e=np.ones(2))
    result=votes(g,g,peak,np.ones(3,bool),size,masks,evidence)
    assert list(result["target"])==[1]
    assert list(result["ratio"])==[1.]
