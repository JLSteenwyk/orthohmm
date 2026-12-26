import pytest

from fragment_panel import choice,shortened


def test_match_and_orientation():
    items = list("abcdefghij")
    assert len(choice(items,100))==3
    assert choice(items,100)==choice(items[::-1],100)
    assert shortened("01234","left")=="012"
    assert shortened("01234","right")=="234"
    assert shortened("0","right")=="0"
    assert shortened("01",None)=="01"
    with pytest.raises(ValueError):
        choice(["a","a"],100)
    with pytest.raises(ValueError):
        shortened("","left")
