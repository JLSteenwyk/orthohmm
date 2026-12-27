import numpy as np
import pytest

from recall_origins import intersections


def test_sparse_families_and_negative_labels():
    idx = np.array([0,1,2,2,2,2,5])
    ref = np.array([1,0,1,1,1,1,1],bool)
    a = np.array([1,1,0,1,0,1,0],bool)
    b = np.array([1,1,0,1,1,0,0],bool)
    found = list(intersections(idx,ref,[("first",ref),("none",~ref & ref)],a,b))
    assert found == [
        dict(index=0,reason="first",both=1,oh_only=0,of_only=0,neither=0),
        dict(index=2,reason="first",both=1,oh_only=1,of_only=1,neither=1),
        dict(index=5,reason="first",both=0,oh_only=0,of_only=0,neither=1),
    ]


@pytest.mark.parametrize("bad", [[], [[1,0],[1,0]], [[1,1]]])
def test_invalid_assignment(bad):
    ref = np.array([1,0],bool)
    parts = [(str(i),np.array(v,bool)) for i,v in enumerate(bad)]
    with pytest.raises(ValueError):
        list(intersections(np.arange(2),ref,parts,ref,ref))
