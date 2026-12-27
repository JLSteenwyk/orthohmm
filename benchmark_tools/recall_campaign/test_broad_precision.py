from fractions import Fraction
from itertools import product
import pytest

from broad_precision import capacity,collect


def test_integer_limits_include_exact_ties():
    for t,f,after,err in product(range(1,7),range(4),range(1,7),range(5)):
        r = capacity(t,f,6,after,err)
        p = Fraction(t,t+f)
        exact = min(k for k in range(err+1) if Fraction(after,after+err-k)>=p)
        full = min(k for k in range(err+1) if Fraction(6,6+err-k)>=p)
        assert (r["remove_fp"],r["remove_at_full_recall"])==(exact,full)
        assert r["possible_by_recall"]==(not full)
        if not f and err:
            assert r["required_more_tp"] is None
        else:
            k = r["required_more_tp"]
            assert Fraction(after+k,after+k+err)>=p
            if k:
                assert Fraction(after+k-1,after+k-1+err)<p


def test_invalid_precision_attempt():
    with pytest.raises(ValueError):
        list(collect([]))
    for t,f,n,a,b in ((0,0,1,1,0),(4,1,3,3,1),(1,0,2,3,0),(1,-1,4,2,0),(1,2,4,1.5,1)):
        with pytest.raises(ValueError):
            capacity(t,f,n,a,b)
