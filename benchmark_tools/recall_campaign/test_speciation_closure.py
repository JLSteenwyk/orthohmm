from functools import lru_cache
from itertools import combinations

import numpy as np
import pytest
import speciation_closure as s


def comb(m):
    # Pectinate species topology: (((0,1),2),3) ...
    n = 2*m-1
    table = np.full((n,n),n-1,np.int32)
    np.fill_diagonal(table,np.arange(n))
    for k in range(1,m):
        p = m+k-1
        low = [*range(k),*range(m,p)]
        table[p,low] = table[low,p] = p
        table[p,k] = table[k,p] = p
        table[k,low] = table[low,k] = p
    return table


def assignments(sp, guide):
    """Enumerate every labelled binary duplication/speciation history on these genes."""
    n = len(sp)
    @lru_cache(None)
    def solve(v):
        if len(v)==1:
            return {frozenset()}
        options = set()
        for i in range(len(v)-1):
            for sub in combinations(v[1:],i):
                left = tuple(sorted((*sub,v[0])))
                right = tuple(k for k in v if k not in left)
                pairs = frozenset(min(x,y)*n+max(x,y) for x in left for y in right)
                internal = [guide[sp[x],sp[y]] for block in (left,right) for x in block for y in block]
                across = {guide[sp[x],sp[y]] for x in left for y in right}
                speciation = len(across)==1 and max(internal)<min(across)
                for a in solve(left):
                    for b in solve(right):
                        options.add(a|b)
                        if speciation:
                            options.add(a|b|pairs)
        return options
    return solve(tuple(range(n)))


@pytest.mark.parametrize("labels", [[0,0,1,1,1],[0,1,0,2,2],[2,1,0,3,1],[0,1,2,3,4]])
def test_least_against_every_history(labels):
    sp = np.array(labels,np.int32)
    n = len(sp)
    guide = comb(int(sp.max())+1)
    histories = assignments(sp,guide)
    all_possible = sorted(set.union(set(),*histories))
    for k in range(len(all_possible)+1):
        for edges in combinations(all_possible,k):
            required = frozenset(edges)
            valid = [h for h in histories if h>=required]
            assert valid
            least = frozenset.intersection(*valid)
            full,_,_,_ = s.complete(sp,guide,np.asarray(edges,np.int64),n*n)
            assert frozenset(full)==least and least in histories


def test_late_witness_does_not_fill_lower_split():
    sp = np.arange(3,dtype=np.int32)
    guide = comb(3)
    edges = np.array([2,5])
    assert s.complete(sp,guide,edges,3)[0].tolist()==[2,5]
    assert s.complete(sp,guide,np.array([1,5]),3)[0].tolist()==[1,2,5]
    with pytest.raises(ValueError,match="capacity"):
        s.complete(sp,guide,np.array([1,5]),2)
    with pytest.raises(ValueError,match="cross-species"):
        s.complete(sp,guide,np.array([1,1]),3)


def test_guide_validation():
    guide = comb(4)
    guide[0,1] = guide[1,0] = 6
    with pytest.raises(ValueError):
        s.check_guide(guide,4)
