import numpy as np
import pytest
import challenge_roots as c


def test_rivals_or_inconsistent_calibration_abstain():
    g=np.array([0,1,2,0,1],np.int32)
    sp=np.array([0,1,1,1,2],np.int32)
    x=np.zeros(5,np.int32)
    y=np.array([0,1,2,3,4],np.int32)
    s=np.array([20.,8.,7.,10.,4.])
    genes,targets,v,wins,n=c.nominate(g,sp,x,y,s,s)
    assert list(genes)==[0,0] and list(targets)==[1,1]
    assert list(v)==pytest.approx([.4,.5]) and list(wins)==[False,True]
    assert list(n)==[2,0,0,0,0]
    for z in ([20.,7.,8.,10.,4.],[20.,8.,8.,10.,4.]):
        genes,targets,v,wins,n=c.nominate(g,sp,x,y,s,np.array(z))
        assert len(genes)==1 and list(v)==[.5]
    g[2]=1
    tied=np.array([20.,8.,8.,10.,4.])
    assert len(c.nominate(g,sp,x,y,s,tied)[0])==2


def test_partner_must_win_both_directions_and_score_own_members():
    g=np.array([0,0,1,1,2,2,3],np.int32)
    sp=np.array([0,1,0,2,2,1,0],np.int32)
    genes=np.array([0,0,1,2,3,4],np.int32)
    hosts=np.array([1,1,1,0,0,1],np.int32)
    votes=np.array([.25,.25,1.,.75,.5,1.])
    p,d,u=c.pairs(g,sp,genes,hosts,votes,np.array([False,False,True,True,False,True]))
    assert d==3 and u==1 and len(p["x"])==1
    assert p["strength_x"][0]==.75 and p["strength_y"][0]==.625
    assert p["votes_x"][0]==2 and p["votes_y"][0]==2
    assert p["D"][0] and p["S"][0]
    assert all(mask[0] for _,_,mask in c.layers(p))
    with pytest.raises(ValueError):
        c.pairs(g,sp,genes,hosts,votes*2,np.ones(len(genes),bool))
    assert not np.any(c.dominant(np.array([0,0]),np.ones(2),1))


def test_recover_float_fit():
    sp=np.array([0,1,2],np.int32)
    q,t=np.array([0,1]),np.array([1,0])
    lengths=np.array([100,200,300])
    s=np.array([220.,240.])/np.sqrt(20000)
    fits=[dict(a=0,b=1,slope=.5,offset=0)]
    assert c.rescale(sp,q,t,s,lengths,fits)==pytest.approx(s)
    with pytest.raises(ValueError):
        c.rescale(sp,q,t,s,lengths,fits*2)
