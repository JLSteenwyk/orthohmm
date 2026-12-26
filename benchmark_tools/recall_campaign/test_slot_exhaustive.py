from itertools import combinations
import numpy as np
import pytest
from slot_exhaustive import targets


def test_target_species_cartesian_closure_against_nested_loops():
    rng = np.random.default_rng(61125)
    for n in (2,5,20,45):
        sp = rng.integers(0,5,n)
        valid = [x*n+y for x,y in combinations(range(n),2) if sp[x]!=sp[y]]
        for fraction in (0,.05,.5,1):
            keys = np.array([k for k in valid if rng.random()<fraction],np.int64)
            got,slots,total = targets(sp,keys)
            wanted = {(a,sp[b]) for k in keys for a,b in (divmod(k,n),divmod(k,n)[::-1])}
            direct = [(x,y) for x,t in wanted for y,v in enumerate(sp) if v==t]
            assert got.tolist()==sorted({min(x,y)*n+max(x,y) for x,y in direct})
            assert len(wanted)==slots and len(direct)==total
    with pytest.raises(ValueError):
        targets(np.array([1,0,1]),np.array([2]))
