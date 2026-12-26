import numpy as np
import pytest
from profile_reconcile import check,profiles,substitute


def test_no_missing_old_pairs_accepted_and_splits_remain_explicit():
    # Old root 3,4,5 contains a detached copy 5 which has no previous calls.
    g=np.array([0,0,2,3,3,3,6])
    posterior=np.array([0,0,0,3,3,5,3])
    old=np.array([1,25])
    proposal=dict(family=np.array([0,0,0,1,1,1,1]),roots=posterior,keys=np.array([2,25,27,34]))
    status=check(g,old,proposal)
    assert status["missing"].tolist()==[True,False]
    assert status["divided"].tolist()==[False,True]
    assert status["live"].tolist()==[True,True]
    assert status["expanded"].tolist()==[False,False]
    ones=np.ones(2,bool)
    selected=proposal["keys"][status["cross"]]
    evidence=np.ones(len(selected),bool)
    status.update(witness=ones,replicated=ones,long=ones,profile=ones,keys=selected,
                  edge=proposal["family"][selected//7],evidence=evidence,high=evidence,tree=evidence)
    for tag,accept,added in profiles(status):
        assert not accept[0]
        new=substitute(g,proposal,accept)
        if tag.startswith("repartition"):
            assert accept[1] and np.array_equal(new[3:],posterior[3:])
            assert added.tolist()==[27,34]
        else:
            assert not accept[1] and not len(added)
            assert np.array_equal(new,g)
    proposal["family"][4]=-1
    with pytest.raises(ValueError,match="source"):
        check(g,old,proposal)
