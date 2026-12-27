import pytest
from direct_bound import apply,guard,result


def base():
    return [dict(tp=9,fp=1,fn=6,all_eligible=5,divisor=w,zero=0) for w in (3,12)]


def test_precision_charged_to_correct_unit():
    data = base()
    assert guard("OrthoBench",data,apply("OrthoBench",data,{0:(3,0),1:(0,1)},[(4,0),(0,2)]))
    assert not guard("OrthoBench",data,apply("OrthoBench",data,{0:(0,1),1:(3,0)},[(0,1),(3,0)]))


@pytest.mark.parametrize("adds,full",(({0:(0,1)},False),({0:(-1,0)},False),({2:(0,1)},False),
                                     ({0:(2,0)},True)))
def test_no_partial_or_impossible_counts(adds,full):
    with pytest.raises(ValueError):
        apply("OrthoBench",base(),adds,[(3,0),(0,2)],full)


def test_scopes():
    data = result()
    assert len(data)==44
    assert all(r["delta"]>=-1.e-14 for r in data if r["choice"]=="guarded")
