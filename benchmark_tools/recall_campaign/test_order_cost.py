from itertools import permutations

import numpy as np
import pytest

from order_cost import packed, stable, verify
from order_summary import comparison, decision


@pytest.mark.parametrize("check",[packed,stable])
def test_integer_ranges_and_permutations(check):
    verify(check)
    for n in (1,2**20,2**20+1,2**21):
        arr = np.empty(0,np.int32)
        check(n,arr,arr,np.empty(0,float))
        q = np.array([n-1,n-1,0,n-1],np.int32)
        t = np.array([n-1,n-1,0,n-1],np.int32)
        s = np.array([3.,3.,1. if n>1 else 3.,3.])
        for indices in permutations(range(4)):
            i = list(indices)
            check(n,q[i],t[i],s[i])
            x = s.copy()
            x[3] = np.nextafter(3.,4.)
            with pytest.raises(ValueError,match="Inconsistent"):
                check(n,q[i],t[i],x[i])


def test_compare():
    ref = dict(inputs="a",ranks="b",ranked="10")
    cells = [dict(**ref,method=x,block=i,position=j,wall_s=.8,cumulative_process_kib=10,
                  cpu_s=.8 if x=="packed" else 1.)
             for i,names in enumerate(permutations(("pair","stable","packed")),1)
             for j,x in enumerate(names,1)]
    assert {r["decision"] for r in comparison(cells,ref)}=={"pair"}
    with pytest.raises(ValueError,match="Incomplete"):
        comparison(cells[:-1],ref)
    cells[1]["ranks"] = "c"
    with pytest.raises(ValueError,match="order"):
        comparison(cells,ref)


def test_choice():
    assert decision(dict(stable=(.09,.25),packed=(.13,.4)))=="stable"
    assert decision(dict(stable=(.09,.25),packed=(.16,.4)))=="packed"
    assert decision(dict(stable=(.02,.1),packed=(.12,.2)))=="pair"
