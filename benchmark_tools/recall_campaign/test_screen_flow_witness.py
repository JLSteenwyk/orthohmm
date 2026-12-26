import numpy as np
from screen_flow_witness import filters


def test_corroboration_is_scoped_to_the_same_partner_source():
    g=np.array([0,0,1,2,2])
    keys=np.array([2,3,7,8])
    votes=np.zeros((4,9),int)
    votes[0,0]=2
    votes[1:3,0]=1
    labels=dict(filters(g,keys,votes))
    assert labels["strict_linked"].tolist()==[True,False,True,False]
    assert labels["one_nomination"].tolist()==[True,False,True,False]
    votes[2,6]=1
    labels=dict(filters(g,keys,votes))
    assert not labels["clean_linked"].any()
    assert labels["strict"].tolist()==[True,False,False,False]
    assert len(labels)==18
