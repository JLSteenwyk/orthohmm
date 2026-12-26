import numpy as np
import pytest
from context_contrast import compare


def test_comparison_separates_new_leaves_and_preserves_old_calls():
    g = np.array([0,0,1,2,2])
    candidate = np.array([0,1,2,3,3])
    prior = np.array([1,2])
    full = dict(pairs=np.array([1,7,8,9,19]),high=np.ones(5,bool))
    result = compare(g,np.array([9]),candidate,prior,full)
    assert result["unchanged"].tolist()==[1]
    assert result["gained_by_tree"].tolist()==[7]
    assert result["lost_by_tree"].tolist()==[2]
    assert result["assigned"].tolist()==[19]
    assert result["recruit"].tolist()==[8]
    assert result["union"].tolist()==[1,2,7,8,19]
    with pytest.raises(ValueError):
        compare(g,np.array([9]),candidate,np.array([1,8]),full)
