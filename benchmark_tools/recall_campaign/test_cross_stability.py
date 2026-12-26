import numpy as np

from cross_stability import compose,pool,veto


def test_explicit_dissent_only():
    tree = dict(family=np.array([7,7,7,-1]),keys=np.array([1]))
    assert veto(np.array([1,2,3]),4,tree).tolist()==[False,True,False]


def test_no_implied_cross_pair_and_priority():
    g = np.arange(4,dtype=np.int32)
    single = np.array([1])
    other = np.array([6])
    trees = dict(C2=dict(family=g*0,keys=other),H2=dict(family=g*0,keys=single))
    trees["G2"] = trees["H2"]
    p = dict(W=single,S=single,C=other,T=single,H=single)
    result = {key:keys.tolist() for key,_,keys,*_ in compose(g,p,trees)}
    assert result["union_SC"]==[1,6] and not result["agreed_SC"]
    assert result["priority_SC"]==[1] and result["priority_CS"]==[6]
    assert pool(g,[single,other])["shared"]==0
