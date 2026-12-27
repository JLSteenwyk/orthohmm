import pytest
import group_witnesses as w


def test_excess_charges():
    marks = {(1,2),(2,3),(2,4)}
    no = {(1,3),(1,4)}
    proof = [(1,3,2,3),(1,4,2,1)]
    assert w.verify(marks,no,proof,4,3)["total"]==4
    with pytest.raises(ValueError):
        w.verify(marks,no,proof,3,4)
    with pytest.raises(ValueError):
        w.verify(marks,no,proof,4,2)
    for bad in [(4,3,2,1),(1,4,0,1),(1,3,2,0),(1,4,1,3),(1,4,3,1)]:
        with pytest.raises(ValueError):
            w.verify(marks,no,[bad],4,4)
    assert w.verify(marks,marks,[(2,4,0,2)],2,2)["total"]==2


def test_components():
    ids = w.roots_by_gene([(1,5),(2,3),(3,5),(2,5),(4,6)])
    assert ids[1]==ids[2]==ids[3]==ids[5]!=ids[4]==ids[6]
