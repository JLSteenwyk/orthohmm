"""Cross-check the criteria used for the conditional paired analysis."""
import numpy as np
import pytest

import paired_requirements as q
import requirements_readback as r


def example(n):
    delta = np.zeros((n,2,5,3))
    delta[:,:,[0,4],1] = .02
    after = np.full_like(delta,.55)
    after[:,:,4,0] = 1
    return delta,after,np.ones((n,2)),np.full((n,2),-1.)


def test_ranks_mean_and_guard_ties():
    delta,after,mean,rank = example(8)
    mean[1,0] = 0
    rank[2,0] = 0
    delta[3,0,4,1] = np.nextafter(.02,0)
    delta[4,0,[0,3],1] = 0,.03  # only secondary
    after[5,0,4,0] = np.nextafter(1.,0)
    delta[6,0,1,2] = -1e-12
    delta[7,0,3,1] = -.01
    flags = q.compare(delta,after,mean,rank)
    assert flags[:,0,9].tolist()==[True]+[False]*6+[True]
    assert flags[:,0,11].tolist()==[True]+[False]*7
    assert flags[:,1].all()


@pytest.mark.parametrize("i",range(4))
def test_nonfinite_not_a_tie(i):
    args = example(1)
    args[i].flat[0] = np.nan
    with pytest.raises(ValueError,match="shape"):
        q.compare(*args)


def test_endpoints_and_joint_counts():
    delta,after,mean,rank = example(5)
    delta[2,0,[0,2],0] = -1e-11
    delta[3,1,4,1] = -.02
    delta[1,1,0,2] = -.01
    flags = q.compare(delta,after,mean,rank)
    rates,totals,patterns = q.summaries(delta[0],delta,flags,"same")
    assert [x["requirements"] for x in totals]==[4,3,2]
    assert {x["seq_p_loss"] for x in patterns}=={0,5}
    assert {x["phy_r_loss"] for x in patterns}=={0,16}
    assert sum(x["draws"] for x in patterns)==5
    assert sum(x["fixed"] for x in rates)==12
    assert all((x["low"] is None)==bool(x["fixed"]) for x in rates)
    delta[0,0,1,2] = -1
    with pytest.raises(ValueError,match="Fixed"):
        q.summaries(delta[0],delta,flags,"same")


def test_midrank_sums_include_target():
    f = np.array([[[.6,.7,.7,.4],[.8,.8,.8,.8]],[[0,0,0,.1],[1,0,0,0]]])
    assert r.order(f,1).tolist()==[4.,6.]
    assert r.order(f,0).tolist()==[5.5,4.]


def test_recomputation_with_ties():
    rng = np.random.default_rng(45)
    data = rng.integers(0,10,(17,2,5,3,3))/10
    data[:,:,4,:,0] = 1
    signs,flags,_,_ = r.checks(data,[*q.OURS,"other"])
    values = data[:,:,:,:2].swapaxes(2,3)
    diff = values[:,1]-values[:,0]
    rank = np.stack([r.order(data[...,2],j) for j in range(2)],axis=2)
    calculated = q.compare(diff,values[:,1],diff[...,2].mean(axis=2),rank[:,1]-rank[:,0])
    assert np.array_equal(signs,np.sign(diff))
    assert np.array_equal(flags,calculated)
    assert q.signs(diff,flags)!=q.signs(diff,~flags)


def test_weighting_versus_smoothing():
    rows = {("a","0"):dict(tp=1,fp=1,fn=0,weight=3),
            ("a","1"):dict(tp=0,fp=2,fn=3,weight=1)}
    w = np.array([[1,1],[0,2]])
    weighted = r.sample(rows,["a"],w,2,False)
    assert np.allclose(weighted[0,0,:2],[3/8,1/2])
    assert np.array_equal(weighted[1,0],[0,0,0])
    swiss = r.sample(rows,["a"],w,2,True)
    assert swiss[0,0,0]==round((3/6+2/6)/2,8)
    assert swiss[1,0,1]==round(2/7,8)
    rows["a","1"]["weight"] = 0
    with pytest.raises(ValueError,match="Grid"):
        r.sample(rows,["a"],w,2,False)
