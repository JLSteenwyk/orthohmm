import numpy as np
import pytest
from relative_divergence import centers,residuals


def test_even_and_sparse_cells():
    c,n=centers(np.array([1,2,1,2,2]),np.array([1.,3.,3.,2.,0.]),4)
    assert c.tolist()==[0.,2.,2.,0.] and n.tolist()==[0,2,3,0]


def test_only_trusted_observations_determine_relative_rate():
    sp=np.tile(np.arange(4),12)
    groups=np.arange(len(sp))//4
    x,y=np.triu_indices(len(sp),k=1)
    same=groups[x]==groups[y]
    keys=(x*len(sp)+y)[same]
    accepted=np.arange(len(keys))>0
    distances=np.tile([.1,.2,.3,.3,.3,.4],12)
    distances[0]=.3
    values=residuals(keys,sp,groups,np.exp(-distances),accepted)
    assert values["complete"].all()
    assert np.exp(values["log_excess"][0])==pytest.approx(3.)
    assert np.max(abs(values["log_excess"][1:])) < 1e-6
    zero=residuals(keys,sp,groups,np.exp(-distances),~np.ones(len(keys),bool))
    assert not zero["complete"].any()


def test_reject_crossing_sources():
    with pytest.raises(ValueError,match="within-root"):
        residuals(np.array([1]),np.array([0,1]),np.array([0,1]),np.ones(1),np.array([True]))
