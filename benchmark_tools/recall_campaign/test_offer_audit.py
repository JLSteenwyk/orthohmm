from fractions import Fraction as F
import pytest
import offer_audit as b
import offer_bound as a


@pytest.mark.parametrize("kind",["f1","precision","recall"])
def test_integer_price_recheck_in_weighted_problem(kind):
    base = ([3,7],[[3,1,8],[5,2,4]])
    stats = [([(0,0),(0,1),(2,3)],[(0,0,2,1),(1,1,2,2),(2,1,1,0)])]
    row,items = b.scaled(base,stats,"OrthoBench")
    assert row==(21,36,13,68)
    actual = a.model((F(36,21),F(13,21),F(104,21)),
            [(u,v,F(t,21),F(f,21)) for u,v,t,f in items],kind,F(1,10**12))
    prices = a.suggest(actual)
    assert b.certify("OrthoBench",row,items,kind,prices)==a.verify(actual,prices)
    with pytest.raises(ValueError):
        b.certify("OrthoBench",row,items,kind,dict(prices,b=0))
    with pytest.raises(ValueError):
        b.certify("OrthoBench",row,items,kind,dict(prices,prices=[[1,-1]]))


def test_loop_charged_once():
    info = dict(b=9*b.UNIT//10,lam=0,prices=[[1,b.UNIT//2]])
    with pytest.raises(ValueError,match="Insufficient endpoint"):
        b.certify("SwissTrees",(1,8,1,2),[(1,1,1,0)],"recall",info)
