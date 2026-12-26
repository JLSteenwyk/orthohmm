import numpy as np
import pytest
from slot_rivals import spectrum


def test_rivals_direction_visibility_and_hidden_correct_alternative():
    # 0--2 proposal; 0--3 correct but nonsignificant. 2--1 is
    # a close, significant alternative inside the source, but not stronger.
    z = dict(sp=np.array([0,0,1,1]),g=np.array([0,0,1,2]),
             keys=np.array([2,3,8,9]),score=np.array([20.,25.,20.,17.]),
             evalue=np.array([.00001,.0001,.00001,.00001]))
    truth = np.array([3,6])
    a,b = spectrum(z,np.array([2]),truth)
    assert a["external","present","true"].item()
    assert not a["all","observed","any"].item()
    assert b["all","close","true"].item()
    assert not b["external","close","any"].item()
    assert not b["all","stronger","true"].item()
    z["keys"] = np.array([2,3,8])
    with pytest.raises(ValueError,match="Unaudited"):
        list(spectrum(z,np.array([2]),truth))
