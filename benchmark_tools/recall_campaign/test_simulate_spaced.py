import pytest
import numpy as np
from simulate_spaced import baseline, nonredundant


def test_vote_guard_applies_only_to_phylogenetic_candidate():
    assert baseline("seq")=="unrestricted"
    assert baseline("phy")=="few_and_unseen"


def test_check_equal_overlaps():
    a=np.array([40000,55000],np.int32)
    b=np.array([60000,40000],np.int32)
    s=np.array([1.1,1.9])
    x,y,w=nonredundant(70000,(a,b,s),(a[:1],b[:1],s[:1]))
    assert not (len(x) or len(y) or len(w))
    with pytest.raises(ValueError):
        nonredundant(70000,(a,b,s),(a,b,s+.0001))
