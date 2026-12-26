import numpy as np
import pytest
import root_challenge_trees as t


def test_joint_strata_no_leakage():
    g=np.repeat(np.arange(16),3)
    b=np.ones(8,bool)
    f=np.full(8,3)
    p=dict(x=np.arange(0,16,2),y=np.arange(1,16,2),size_x=f,size_y=f,overlap=b,distinct=b,
           votes_x=f,votes_y=f,D=b,S=b,win_x=b,win_y=np.arange(8)<4)
    records=t.partition(g,p,np.arange(1,49),2)
    assert list(records)==[4,5,6,7,0,1,2,3]
    assert [i for i,v in records.items() if v["pilot"]]==[5,7,1,3]
    assert sum(r["weight"] for r in records.values() if r["pilot"])==8
    assert all(v["size"]==6 and v["strict"]==(i<4) for i,v in records.items())


def test_within_and_cross():
    g=np.array([3,5,3,3,5,5])
    prior=np.array([2,3,10])
    counts=t.check_prior(g,prior)
    assert counts[3]==2 and counts[5]==1
    with pytest.raises(ValueError):
        t.check_prior(g,np.array([1]))
    with pytest.raises(ValueError):
        t.split_calls(g,prior,np.array([2,3]))
    a,x=t.split_calls(g,prior,np.array([15*2,1*2,2*2,4*2+1,5*2+1,10*2]))
    b,y=t.split_calls(g,prior,np.array([3*2,1*2+1,4*2+1,8*2]))
    keys,tags=t.calls(x,y)
    assert (a,b)==(2,1)
    assert list(keys)==[1,4,5,8] and list(tags)==[11,15,5,2]
    assert t.calls(x[:0],y[:0])[1].size==0
