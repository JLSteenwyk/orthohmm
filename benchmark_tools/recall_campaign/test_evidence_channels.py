import numpy as np
import pytest

from evidence_channels import annotate, channel, directions, joined
from tier_report import basis, describe, split, states


def test_confidence_does_not_imply_a_joint_tree():
    info = dict(cross_family_confidence="medium",families=1,source_families=2,
                evidence={"hmm_complement":1})
    data = [dict(recovery_family="join",source_family=str(i),evidence="hmm_complement",genes=genes)
            for i,genes in enumerate(["a,b","c"])]
    sources = joined(data,"abcd",info)
    assert channel("b","c","medium",sources)==3
    assert channel("a","b","medium",sources)==2
    assert channel("a","d","high",sources)==1
    with pytest.raises(ValueError):
        channel("b","c","high",sources)
    with pytest.raises(ValueError):
        joined(data[:1],"abc",info)
    with pytest.raises(ValueError):
        joined(data*2,"abc",info)


def test_search_directions_are_not_a_best_hit_count():
    # (0,1) only reverse, (0,2) only forward, (1,2) both, (1,3) neither.
    q = np.array([1,1,0,1,2],np.int32)
    t = np.array([0,2,2,2,1],np.int32)
    assert directions(np.array([1,2,6,7]),q,t,4).tolist() == [1,1,2,0]
    with pytest.raises(ValueError):
        directions(np.array([4]),q,np.array([1]),4)


def test_unlabelled_not_false_and_empty_denominator():
    data = list(annotate({},np.array([9,9,9]),np.array([1,0,0],bool),np.array([0,0,1],bool)))
    row, = data
    record = {k:str(v) for k,v in row.items()}
    assert row["unlabelled"]==1 and row["after"]=="hmm_complement"
    v = basis(record)
    result = describe(np.array([v,[0,0,0,0]]),np.eye(2))
    assert result["observed_ppv"]==.5 and result["defined_draws"]==1
    assert result["labelled_fraction"]==pytest.approx(2/3)
    assert describe(np.array([[1,0,0,1]]),None)["observed_ppv"] is None
    assert list(split(row))[:2]==[("recovery","hmm_complement"),("added","hmm_complement")]
    for bad in (dict(before="native_high"),dict(tp="2"),dict(directions="4")):
        with pytest.raises(ValueError):
            basis({**record,**bad})


def test_conserves_changes_in_confidence():
    old = dict(arm="control",predictions=4,cross=0,search="x")
    new = dict(arm="recovery",predictions=6,cross=3,search="x")
    def event(a,b,n):
        return dict(before=a,after=b,tp=n,fp=0,unlabelled=0,
                    predicted=n,directions="0")
    observed = [event("none","hmm_island",3),event("native_high","native_medium",3),
                event("native_high","none",1)]
    result = states(observed,old,new)
    assert [result[k+"_tp"] for k in ("added","retained","lost")]==[3,3,1]
    with pytest.raises(ValueError):
        states(observed,old,{**new,"cross":2})
