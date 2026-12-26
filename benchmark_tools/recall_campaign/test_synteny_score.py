import numpy as np
import pytest
import synteny_score as s


def model():
    return dict(species=np.array([1,2,3,3,2,1]),site=np.array([0,0,0,0,1,1]),
                track=np.array([0,1,0,1,0,1]),repair=np.array([0,0,1,0,0,0]),
                confidence=np.array([.95,.95,.95,.95,.8,.8]))


def test_all_missing_and_single_copy_loss():
    labels=s.reference_pairs(**model())
    assert list(labels["keys"])==[1,2,3,8,9,29]
    assert list(labels["positive"])==[0,1,0,0,1,0]
    pred=labels["keys"]>0
    out=list(s.summaries(labels,pred,np.zeros(6,bool)))
    assert out[0]["n"]==5 and out[0]["precision"]==.4 and out[0]["added_fp"]==3
    assert out[1]["fpr"]==1 and out[1]["recall"] is None
    assert out[2]["n"]==4 and out[2]["f1"]==pytest.approx(2/3)
    assert out[3]["n"]==0 and out[3]["f1"] is None
    assert out[4]["tp"]==2 and out[4]["fp"]==4
    assert out[8]["tp"]==1 and out[8]["fp"]==2


def test_no_confidence_variation_within_site():
    for a,b in (("confidence",.01),("species",3)):
        fields=model()
        fields[a][0]=b
        with pytest.raises(ValueError):
            s.reference_pairs(**fields)


def test_between_site_unlabelled():
    fields=model()
    probe=s.reference_pairs(**fields)
    keys=np.array([1,2,4])
    tags=s.diagnostics(fields,np.array([0,0,0,1,1,0]),keys,np.isin(probe["keys"],keys),0)
    assert tags["within_scope"]==2 and tags["unlabelled"]==1
    assert tags["outside_groups"]==1 and tags["split_high_tracks"]==1
    assert tags["covered"]==4
    with pytest.raises(ValueError):
        s.diagnostics(fields,np.arange(6),np.array([16,22]),np.ones(2,bool),0)


def test_unordered_pairs():
    keys,n=s.packed([("b","a"),("a","b"),("b","c")],dict(a=0,b=1,c=2))
    assert list(keys)==[1,5] and n==1
