import numpy as np
import pytest

from complement_audit import validate


def test_ancestral_closure_never_becomes_a_pair_prediction():
    g = np.array([0,0,2,3])
    after = np.array([0,0,0,3])
    groups = [[0,1],[2],[3]]
    control = {(0,1)}
    merged,explicit = validate(g,after,[1],[2],groups,control,1)
    assert merged=={(0,1),(0,2),(1,2)}
    assert explicit=={(0,2)}
    for invalid in ([1],[7],[2,2]):
        with pytest.raises(ValueError):
            validate(g,after,[1],invalid,groups,control,1)
    with pytest.raises(ValueError):
        validate(g,after,[1],[2],groups,control,2)
