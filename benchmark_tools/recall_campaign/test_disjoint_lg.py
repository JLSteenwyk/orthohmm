import pytest
from disjoint_lg import eligible


def test_require_both_rates_complete_at_both_sizes():
    x = [(dict(taxa=s,complete=4,qualified="True")) for s in [16,56]]
    keys = {16:[1,2],56:[3,4]}
    eligible(x,keys)
    for other in ([],x[:1],[x[0],x[0]],[x[0],dict(x[1],qualified="False")],[x[0],dict(x[1],complete=2)]):
        with pytest.raises(ValueError):
            eligible(other,keys)
