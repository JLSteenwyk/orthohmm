import numpy as np
import pytest
from join_support import features, policies
from verify_spaces import rescore, secondary, engine, verify_overlap


def bridge(score,e=None):
    # Two copies from A join two different taxa.
    g=np.array([0,0,1,1])
    sp=np.array([0,0,1,2])
    info=dict(a=np.array([0]),b=np.array([1]),n=np.array([4]))
    pair=np.array([2,3,6,7])
    code=np.array([2,3,6,7,8,9,12,13])
    v=np.array(score)
    scores=np.r_[v,v[[0,2,1,3]]]
    evidence=dict(keys=code,score=scores,evalue=np.where(scores>0,1e-6,1.) if e is None else e)
    return policies({**info,**features(g,sp,info,pair,evidence)})


def test_connected_and_copy_support():
    diagonal=bridge([3.,0,0,1.])
    assert diagonal["all_genes"] and not diagonal["balanced"] and not diagonal["connected"]
    hidden=bridge([3.,2.,0,0])
    assert hidden["all_taxa"] and not hidden["copies"] and not hidden["connected"]
    supported=bridge([3.,2.,1.5,0])
    assert supported["connected_balance"] and not supported["complete"]
    assert all(bridge([3.,2.,1.5,1.]).values())
    e=np.full(8,1e-6)
    e[[8-3,7]]=1e-4
    assert not bridge([1.,1.,1.,1.],e)["copies"]


def test_empty_and_missing():
    g=np.arange(2)
    empty=np.array([],np.int64)
    info=dict(a=empty,b=empty,n=empty)
    ev=dict(keys=empty,score=empty,evalue=empty)
    assert all(not len(mask) for mask in policies({**info,**features(g,g,info,empty,ev)}).values())
    with pytest.raises(ValueError,match="Missing"):
        features(g,g,info,np.array([1]),ev)


def test_database_calibration_survives_packing():
    S=secondary.SpeciesSequences
    lengths=np.array([50,100,60,90],np.int32)
    flat=np.array([1,2,3,0,1]*60,np.uint8)
    offsets=np.array([100,0,240,150],np.int64)
    db=S("toy",range(4),flat,offsets,lengths)
    sp=np.array([1,0,0,1])
    r=rescore(db,sp,np.array([1]),1)
    assert r["keys"].tolist()==[1,4]
    q=S("one",range(1),flat[100:150],np.array([0],np.int64),lengths[:1])
    t=S("two",range(2),np.r_[flat[:100],flat[240:]],np.array([0,100],np.int64),lengths[1:3])
    prior=engine._score_candidates(q,t,np.array([0],np.int32),np.array([0,1],np.int64),
        engine.get_matrix("BLOSUM62"),engine.get_background_freqs("BLOSUM62"),
        *engine.get_ka_params("BLOSUM62"),64,1,use_gpu=False)
    assert verify_overlap(4,r,dict(x=np.array([0]),y=np.array([1]),score=prior.scores,e=prior.evalues))[0]==0
    with pytest.raises(ValueError,match="increasing"):
        rescore(db,sp,np.array([1,1]),1)
    with pytest.raises(ValueError,match="cross-species"):
        rescore(db,sp,np.array([3]),1)
