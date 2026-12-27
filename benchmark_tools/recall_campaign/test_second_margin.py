import numpy as np
import pytest

from second_margin import margins


def test_score_neighbor_and_evalue_underflow():
    qlen = np.array([200,200,250],np.int32)
    total = np.full(3,6_000_000,np.int64)
    target = np.full(3,400,np.int32)
    boundary = int(np.floor(np.log(.134*200*6_000_000/1.e-4)/.3176))
    raw = np.array([boundary,boundary+1,12000],np.int32)
    scores = raw/np.sqrt(qlen.astype(float)*target)
    values = .134*qlen*total*np.exp(-.3176*raw)
    row = margins(raw,qlen,total,values,target,scores)
    assert (row["passed"],row["zero_evalues"],row["pass_by_one"],row["miss_by_one"])==(2,1,1,1)
    with pytest.raises(ValueError):
        margins(raw,qlen,total,values,target,scores+.0001)
    with pytest.raises(ValueError):
        margins(raw,qlen,total,np.zeros_like(values),target,scores)
    with pytest.raises(ValueError):
        margins(raw,qlen,total*1000,values,target,scores)
