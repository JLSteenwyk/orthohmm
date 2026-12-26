import numpy as np
import pytest

from seq_pair_score import restrict,gate,SEQ,ENDPOINTS


def test_no_deletion_outside_closure():
    p = np.array([1,2,5,7,9])
    assert restrict(p,np.array([1,5,9])).tolist()==[2,7]
    assert restrict(p,p).size==0
    assert np.array_equal(restrict(p,p[:0]),p)
    for x in ([3],[11],[2,1],[1,1]):
        with pytest.raises(ValueError):
            restrict(p,np.array(x))


def test_a_precision_gain_does_not_buy_any_net_recall_loss():
    def panel(p,r,f):
        return {SEQ:{k:(p,r,f) for k in ENDPOINTS},
                "competitor":{k:(.5,.55,.52) for k in ENDPOINTS}}
    base = panel(.5,.5,.5)
    current = panel(.6,.6,.6)
    assert not gate(panel(.9,.599,.72)[SEQ],(base,base,current))["pass_points"]
    assert gate(panel(.9,.6,.72)[SEQ],(base,base,current))["pass_points"]
