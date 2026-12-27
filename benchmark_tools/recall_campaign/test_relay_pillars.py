import pytest

from relay_pillars import products


def test_only_added_known_relationships():
    before = [0,0,1,2,3]
    after = [2,2,2,2,3]
    case, = products(before,after,{0:"A",1:"A",2:"B"})
    assert case[1]==set() and case[2]=={(0,2),(1,2)}
    assert case[0]["units"]==3 and case[0]["origins"]==2
    with pytest.raises(ValueError):
        list(products(after,before,{}))
