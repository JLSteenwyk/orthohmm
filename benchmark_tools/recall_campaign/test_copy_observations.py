import numpy as np
import pytest
from copy_observations import incidence


def test_co_membership_and_native_bits_are_independent():
    a = np.array([0,1,1,0],bool)
    b = np.array([0,1,0,0],bool)
    pos = [a,b,a,b]
    sources = [set("AB"),set("A"),set(),set("B")]
    direct = [set("DE"),set("AE"),set("BF")]
    rows = incidence(pos,sources,[b,b,a],direct)
    labels = {(r["label"],r["partition"],r["native"]):r["n"] for r in rows}
    assert labels["positive",0,0]==2
    assert labels["positive",15,7]==labels["positive",5,4]==1
    assert labels["negative",3,2]==labels["negative",9,4]==1
    assert labels["negative",0,3]==labels["negative",0,1]==1
    assert labels["negative",0,4]==1
    with pytest.raises(ValueError,match="universes"):
        incidence(pos,sources,[a,b],direct)
