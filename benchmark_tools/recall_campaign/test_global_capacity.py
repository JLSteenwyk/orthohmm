import numpy as np
import pytest

import global_capacity as c


def test_entire_membership_not_just_representatives():
    first=np.array([1,1,1,2,2,0])
    second=np.array([1,1,0,2,2,0])
    group=c.consensus(first,second)
    assert np.array_equal(c.stable(second,first),[0,0,0,1,1,1])
    assert np.array_equal(c.stable(first,second),[1,1,0,1,1,0])
    assert c.stable(first,group).all() and c.stable(second,group).all()
    for i in range(6):
        assert np.array_equal((group==group[i]),(first==first[i])&(second==second[i]))
    with pytest.raises(ValueError):
        c.consensus(first,second[:3])
    with pytest.raises(ValueError):
        c.stable(first,second-1)


def test_scope_requires_mixed_hosts_and_multiple_copies():
    g=np.array([0,0,1,1,1,2,2])
    sp=np.array([0,1,2,1,1,0,0])
    old=np.arange(len(g))
    all_groups,small,*_=c.census(g,old,sp,old)
    assert all_groups["groups"]==3
    assert small["affected"]==7 and small["rebuild"]==1 and small["tree_genes"]==3
    assert small["outside_candidate"]==7
