import numpy as np
from combined_challenge import transfer,score


def test_abstain_when_missing_classes_parents_or_recipients():
    x=np.ones((10,25),np.float32)
    source=np.arange(10)<8
    assert transfer(x,source,np.arange(10),np.ones(10,bool))=={}
    assert transfer(x,source,np.arange(10)%3,np.arange(10)%2==1)=={}
    assert transfer(x,np.ones(10,bool),np.arange(10),np.arange(10)%2==1)=={}


def test_two_different_endpoints():
    names=["a","b","c"]
    ids={k:i for i,k in enumerate(names)}
    truth=dict(scope="root-origin duplication/loss histories; no transfer",families={"x":names},
               ortholog_pairs=[("a","b"),("a","c")])
    pred=(names,ids,np.array([1]),np.array([1,2]),np.array([0,0,1]),np.zeros(3,int),{})
    native,ancestral=score(pred,(None,truth,None,ids,None),dict(tp=1,fp=0,fn=1))
    assert native["d_tp"]==1 and ancestral["d_tp"]==2
    assert native["d_fp"]==ancestral["d_fp"]==0
