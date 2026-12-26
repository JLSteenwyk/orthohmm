import numpy as np
import pytest

from atomic_groups import split


def test_preserve_an_indirect_path_and_unselected_intra_cluster_pair():
    group=np.array([0,0,0,1,1,1])
    links=np.array([1,2,8,22,29])
    g,retained=split(group,links,np.array([True,False,True,False,True]))
    assert retained.tolist()==[True,True,True,False,True]
    assert g.tolist()==[0,0,0,3,4,4]
    with pytest.raises(ValueError,match="cross-boundary"):
        split(group,np.array([3]),np.array([True]))
