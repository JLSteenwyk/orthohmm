import numpy as np
import pytest
from copy_contrast import evaluate,scores,triple,assignment


def test_dense_block_sandwich_matches_paired_totals():
    rng = np.random.default_rng(1140)
    x,y,z = rng.integers(0,21,(3,181))
    s = scores()
    n,ok,a,b = triple(x,y,z,s)
    site = np.maximum(np.maximum(x,y),z)<20
    assert ok and n==int(site.sum())
    block = np.arange(len(x))[site]//32
    def estimate(diff):
        residual = np.bincount(block,diff-diff.mean())
        return sum(diff)/max(1,np.sqrt(np.sum(residual**2)*6/5))
    p,q,r = s[x[site],y[site]],s[x[site],z[site]],s[y[site],z[site]]
    assert np.isclose(a,estimate(p-q))
    assert np.isclose(b,max(a,min(estimate(r-q),estimate(r-p))))


def aligned(chars):
    return np.array([np.frombuffer(seq.encode(),np.uint8) for seq in chars])


def test_copy_disagreement_and_recent_duplicates():
    rows = aligned(["A"*160,"W"*160,"W"*160,"X"*160])
    x,y = np.array([0,1]),np.array([1,0])
    a = evaluate(rows,np.array([0,1,1,1]),x,y)
    assert np.array_equal(a[0],a[1])
    assert a[0,:5].tolist()==[2,1,0,160,0]
    assert a[0,5]>3
    rows[2] = rows[0]
    assert np.all(evaluate(rows,np.array([0,1,1,1]),x,y)[:,4:]<0)
    b = evaluate(rows[:2],np.array([0,1]),x,y)
    assert b[0].tolist()==[0,0,0,160,0,0]
    with pytest.raises(ValueError):
        evaluate(rows,np.ones(4,int),x,y)


def test_minimum_common_sites_and_four_blocks():
    s = scores()
    x,y,z = np.zeros((3,120),np.uint8)
    assert not triple(x[:96],y[:96],z[:96],s)[1]
    z[1:74] = 20
    assert not triple(x,y,z,s)[1]
    z[33] = 0
    assert triple(x,y,z,s)==(48,True,0.,0.)


def test_assignment_preserves_group_coordinates():
    key = np.array([2,4,8,14])
    groups = np.array([5,4,5,4,5])
    assert {k:v.tolist() for k,v in assignment(key,groups,5).items()}=={4:[2],5:[0,1,3]}
    with pytest.raises(ValueError):
        assignment(np.array([1]),groups,5)
