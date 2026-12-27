from itertools import combinations

import pytest

import group_constraints as g


def partitions(n,prefix=(0,)):
    if len(prefix)==n:
        yield prefix
        return
    for v in range(max(prefix)+2):
        yield from partitions(n,prefix+(v,))


def test_all_partitions_respect_capacities():
    sp = {i:"AABBCC"[i-1] for i in range(1,7)}
    truth = {(1,2),(1,3),(2,3),(2,4),(3,5),(3,6),(4,5)}
    positive = g.cross(truth,sp)
    false = g.cross(set(combinations(sp,2))-truth,sp)
    r,data,proof = g.design("test","unit",len(truth),positive,false)
    assert r["within"]==1 and r["two_step"]>0 and r["forced_negative"]==len(false)
    assert proof
    for p in partitions(6):
        def linked(x,y):
            return p[x-1]==p[y-1]
        fp = sum(linked(*q) for q in false)
        fn = sum(not linked(*q) for q in positive)
        if not fn:
            assert fp==len(false)
        assert all(t["fn_cost"]*fn+t["fp_cost"]*fp>=t["total"] for t in data)


def test_a_long_path_need_not_have_a_closed_triple():
    chain = {(1,2),(2,3),(3,4)}
    row,profiles,certs = g.design("t","u",3,chain,{(1,4),(2,5)})
    assert row["forced_negative"]==1 and row["two_step"]==0 and not certs
    assert not any(r["total"] for r in profiles)
    assert not g.forced(set(),{(1,2)})
    with pytest.raises(ValueError):
        g.connected([(2,1)])


def test_double_eligibility():
    info,p,c = g.design("t","u",1,{(2,3)},{(2,3)})
    assert info["overlap"]==1 and all(r["v"]==0 for r in c)
    assert all(r["total"]==1 for r in p)
    assert list(g.allocate([((1,3),2,((1,2),(2,3)))]*2,3,4))==[(1,3,2,3)]
