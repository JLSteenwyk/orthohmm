import numpy as np
import pytest
from flow_bounds import attribution,Outcome
from reference import Reference


def test_clean_and_confounded_sources_are_separated():
    r=Reference("SwissTrees",[("a",0,1,True,False),("a",0,2,False,False),
        ("b",3,4,True,False)],np.arange(5))
    before=Outcome(r,pairs=np.empty(0,np.int64))
    after=Outcome(r,pairs=np.array([1,2,19]))
    safe,all_pos,stats=attribution(r,before,after,np.array([1,1,1,2,2]))
    assert safe.tolist()==[False,False,True]
    assert all_pos.tolist()==[True,False,True]
    assert stats["added_fp"]==stats["mixed_blocks"]==stats["clean_blocks"]==1
    assert 0<stats["clean_df"]<stats["upper_df"]
    with pytest.raises(ValueError,match="errors"):
        attribution(r,before,after,np.array([1,1,2,2,2]))
    with pytest.raises(ValueError,match="additive"):
        attribution(r,after,before,np.ones(5,int))


def test_vgnc_negatives_are_gene_pairs_not_reference_indices():
    r=Reference("VGNC",[("a",0,1,True,False)],np.arange(3))
    r.vgnc={0:"a",1:"a",2:"b"}
    r.species_labels[0].add("b")
    r.species_labels[2].add("a")
    before=Outcome(r,pairs=np.empty(0,np.int64))
    after=Outcome(r,pairs=np.array([1,2]))
    safe,all_pos,stats=attribution(r,before,after,np.full(3,7))
    assert not safe.any() and all_pos.all()
    assert stats["top5_fp"]==stats["added_fp"]==stats["mixed_blocks"]==1
