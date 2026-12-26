from itertools import combinations
import numpy as np
import pytest
from simulate_combined import membership_score,families


def test_closure_includes_same_species_and_counts_false_merges():
    group=np.array([1,1,2,4,4,4,7])
    truth=np.array([0,1,1,1,1,1,0])
    pairs=lambda labels:{(i,j) for i,j in combinations(range(len(group)),2) if labels[i]==labels[j]}
    a,b=pairs(group),pairs(truth)
    t=membership_score(group,truth)
    assert (t["tp"],t["fp"],t["fn"])==(len(a&b),len(a-b),len(b-a))
    assert t["f1"]==2*len(a&b)/(len(a)+len(b))
    with pytest.raises(ValueError,match="Not ancestral"):
        families([],{"scope":"invalid"})
