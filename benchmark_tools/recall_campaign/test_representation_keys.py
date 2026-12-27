import numpy as np
import pytest

from representation_keys import packed,partition,topology


def test_raw_splits_ignore_root_but_not_sister_assignment():
    rename = dict(a="w",b="x",c="y",d="z")
    first,second,third = "((a,b),(c,d));","(a,(b,(d,c)));","(a,(c,(d,b)));"
    assert topology(first,rename,False)==topology(second,rename,False)
    assert topology(first,rename,True)!=topology(second,rename,True)
    assert topology(first,rename,False)!=topology(third,rename,False)
    with pytest.raises(ValueError,match="leaf set"):
        topology("(a,b,d);",rename,True)


def test_weight_association_and_partition_after_mapping():
    values = np.array([1.,3.])
    assert packed([0,2],values)==packed([2,0],values[::-1])
    assert packed([0,2],values)!=packed([2,0],values)
    with pytest.raises(ValueError,match="Duplicate"):
        packed([0,0],values)
    a = partition([["a","b"],["c"]],dict(a="x",b="y",c="z"))
    assert a==partition([["Z"],["Y","X"]],dict(Z="z",X="x",Y="y"))
    with pytest.raises(ValueError,match="partition"):
        partition([["a","b"],["a"]],dict(a="x",b="z"))
