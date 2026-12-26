import numpy as np
import pytest
from combined_review import partition,from_encoded,classify,summary,ENDPOINTS,CONDITIONS


def test_overlap_and_false_types():
    raw=partition([0,0,2,3])
    after=partition([0,0,0,0])
    info=classify(raw,after,raw|{(1,2)},partition([0,0,0,3]),np.array([0,1,1,2]))
    assert (info["true"],info["false"],info["within_family_false"],info["cross_family_false"])==(1,4,1,3)
    assert info["same_species"]==1
    with pytest.raises(ValueError,match="Non-additive"):
        classify(after,raw,set(),set(),np.zeros(4))
    with pytest.raises(ValueError,match="Invalid pair"):
        from_encoded([1,1],3)


def test_summary_preserves_unequal_coverage():
    attempts=[dict(seed=s,condition=c,status="complete" if s==1 or j==0 else "no_markers")
              for s in (1,2) for j,c in enumerate(CONDITIONS)]
    scores=[dict(**r,endpoint=k,precision=1,recall=1,f1=1,d_precision=0,d_recall=.02,d_f1=.01,
                 d_tp=1,d_fp=0) for k in ENDPOINTS for r in attempts if r["status"]=="complete"]
    z=summary(scores,attempts)
    assert len(z)==18
    assert all(r["seeds"]==(2 if r["condition"]==CONDITIONS[0] else 1) for r in z)
    with pytest.raises(ValueError,match="Missing outcome"):
        summary(scores[1:],attempts)
