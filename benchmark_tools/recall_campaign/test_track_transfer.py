import pytest
from track_transfer import split,key


def test_disjoint_rate_balanced_assignments():
    q = [(i//2,i%2) for i in range(20)]
    a,b = [split(q,j) for j in (0,1)]
    assert len(set(a)|set(b))==20 and len(a)==len(b)==10
    assert set(k for k,v in a)==set(range(10)) and sum(v for k,v in a)==5
    assert len({key(n,t,s) for n in (12,20) for t in range(3) for s in range(2)})==12
    with pytest.raises(ValueError):
        split(q,2)
