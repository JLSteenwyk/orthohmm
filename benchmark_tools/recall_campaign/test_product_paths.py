from itertools import combinations
from types import SimpleNamespace

import numpy as np
import pytest

import product_paths as p


def test_product_paths_with_native_outside():
    a = {1:2,3:2,4:2,5:3,8:3,9:3}
    b = {1:3,3:2,4:2,5:3,8:2,9:2}
    sp = {1:"A",3:"B",4:"C",5:"B",8:"A",9:"B"}
    native = {(3,4),(1,5),(8,9),(3,8),(4,5)}
    keys = np.array([p.q.packed(*k) for k in native])
    labels = [(i,j) for i,j in combinations(sp,2) if sp[i]!=sp[j]]
    reference = p.mask_counts(({(i,j) for i,j in labels if a[i]==a[j]},
                               {(i,j) for i,j in labels if b[i]==b[j]},native))
    assert p.combinations3(a,b,sp,keys)=={k:reference[k] for k in range(1,8)}
    assert reference[4]==1


def test_product_coverage():
    panel = SimpleNamespace(genes={"a":1,"b":3},sp={1:2,3:2},owners={"a":2,"b":2})
    assert p.labels(panel,[["a","b"]],1)=={1:0,3:0}
    with pytest.raises(ValueError,match="exhaustive"):
        p.labels(panel,[["a"],["a","b"]],2)
    with pytest.raises(ValueError,match="Wrong partition"):
        p.labels(panel,[["a","b"]],2)
