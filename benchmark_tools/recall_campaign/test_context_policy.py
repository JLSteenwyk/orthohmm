import numpy as np
from context_policy import support,policies,Leaders


def test_local_opposition_and_partial_background():
    sp = np.arange(5)
    g = np.array([0,0,2,3,4])
    prior = np.array([1])
    full = dict(pairs=np.array([2,8,13]),family=np.zeros(5,int),
                high=np.array([False,True,True]),roots=np.zeros(5,int))
    leaders = Leaders(np.array([0,1,1,2,2,2]),np.array([2,0]),np.ones(2),np.zeros(2))
    z = support(g,prior,g,full,np.array([13]),sp,leaders)
    assert z["votes"].tolist()==[2,0,0] and z["free"].tolist()==[1,1,2]
    assert z["source"].tolist()==[False,False,True] and not z["parent"].any()
    modes = dict(policies(z))
    assert modes["source:concordant:all"].tolist()==[False,False,True]
    assert modes["open:recruit:reciprocal"].tolist()==[True,False,False]
    assert len(modes)==168
