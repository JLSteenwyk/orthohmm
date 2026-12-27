import itertools

import numpy as np
import pytest

import perturb_grouping as pg


def test_directional():
    rng=np.random.default_rng(1)
    for n in (1,3,9):
        size = rng.integers(1,10,size=n)
        for _ in range(20):
            x,y = rng.integers(0,n,size=(2,n))
            a,b = np.repeat(x,size),np.repeat(y,size)
            truth = [0,0]
            for i,j in itertools.combinations(range(len(a)),2):
                if (a[i]==a[j])!=(b[i]==b[j]):
                    truth[int(b[i]==b[j])] += 1
            assert pg.disagreements(x,y,size)==tuple(truth)


def test_propagation():
    # Two mutually incompatible neighbors of group 0. Boosting taxon 2
    # can change the status of links not incident to taxon 2.
    sp = np.array([0,1,1,2])
    g = np.array([0,1,2,2])
    x = np.array([0,0,0])
    y = np.array([1,2,3])
    v = dict(pair=g[y],x=x,y=y,gap=np.zeros(3),reciprocal=np.zeros(3,bool),
             score=np.array([6.,1.,4.]),groups=g,owner=np.array([0,0,2]))
    model = pg.Perturb("phy",v,sp)
    assert list(model.project(2,2.)[0])==[2,1,2]
    result,changes=pg.sample("phy",v,v["owner"],sp)
    assert list(result["source"])==[0,1]
    assert changes[-1]["lost"]==1 and changes[-1]["gained"]==2
    assert changes[0]["retained"]==0
    with pytest.raises(ValueError,match="priorities"):
        pg.Perturb("phy",dict(v,owner=np.arange(3)),sp)
