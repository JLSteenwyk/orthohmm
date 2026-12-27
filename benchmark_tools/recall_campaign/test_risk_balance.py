import numpy as np
import pytest

from matched_risks import compress, counts, indicators
from risk_balance import contrast


def blocks():
    unit = np.array([1,1,3,3,5,5,5,5,6])
    a = np.array([1,0,1,0,1,1,1,0,1],bool)
    b = ~a
    x = np.array([1,1,0,1,0,0,0,0,1],bool)
    y = np.array([1,1,1,0,0,0,0,0,1],bool)
    calls = indicators(x,y,b)
    return list(compress(unit,calls,a,b)),counts(calls[a]),counts(calls[b])


def test_equal_unit_not_equal_occurrence():
    rows,a,b = blocks()
    z = contrast(rows,a,b)
    assert len(rows)==3 and z["matched"]==3 and z["a_only"]==1 and not z["b_only"]
    assert z["a_n"]==5 and z["b_n"]==3
    assert z["a_recovery"]==pytest.approx(2/3)
    assert z["b_recovery"]==pytest.approx(1/3)
    assert z["gain_gap"]==pytest.approx(2/3)
    assert z["vs_peer_gap"]==pytest.approx(4/3)


def test_no_match_not_zero():
    rows,a,b = blocks()
    empty = dict.fromkeys(a,0)
    z = contrast([],empty,empty)
    assert not z["matched"] and z["recovery_gap"] is None
    v = np.array([True,False])
    calls = indicators(v,v,v)
    z = contrast(list(compress(np.arange(2),calls,v,~v)),counts(calls[v]),counts(calls[~v]))
    assert z["gain_gap"] is None and z["a_only"]==z["b_only"]==1


@pytest.mark.parametrize("field",["units","a_n","a_added","b_control","b_lost","a_of_only"])
def test_reconciliation(field):
    rows,a,b = blocks()
    rows[0][field] += 1
    with pytest.raises(ValueError):
        contrast(rows,a,b)
