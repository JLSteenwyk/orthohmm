import numpy as np
import pytest

import sync_screen as ss


def test_connected_not_sufficient_for_complete():
    x,y = np.array([(0,2),(0,5),(2,5),(1,3),(1,4),(6,7)]).T
    assert ss.complete(9,x,y).tolist()==[0,1,0,3,4,0,6,6,8]
    assert ss.complete(9,x[::-1],y[::-1]).tolist()==[0,1,0,3,4,0,6,6,8]
    assert ss.complete(3,x[:0],y[:0]).tolist()==[0,1,2]
    with pytest.raises(ValueError,match="Repeated"):
        ss.complete(9,np.r_[x,x],np.r_[y,y])


def test_disagreement_precedes_union():
    info = dict(x=np.array([0,0,1]),y=np.array([1,2,2]),count=np.ones(3,int),
                best=np.array([True,False,False]),single=np.array([True,True,True]),
                initial_clash=np.array([0,1,0]),current_clash=np.zeros(3,int),
                initial_out=np.zeros(3,int),current_out=np.zeros(3,int),initial_common=np.array([0,1,1]))
    m = dict(ss.versions(3,info))
    assert len(m)==8
    assert m["clique.slot"].tolist()==[0,0,0]
    assert m["clique.clean"].tolist()==[0,1,2]
    assert m["pair.clean"].tolist()==[0,0,2]
    assert m["pair.supported"].tolist()==[0,1,2]


def test_tie_order_stable_before_transfer():
    rows = [dict(advance="True",mean_F1=".82",experiment=e) for e in ("b","a")]
    rows.append(dict(advance="False",mean_F1=".99",experiment="c"))
    assert ss.select(rows)=="a" and ss.select(rows[-1:]) is None
