import numpy as np
import pytest
import synteny_check as c


def test_blocks_and_missing_denominators():
    data=dict(positive=np.array([1,1,0,0],bool),site=np.array([0,29,77,100]))
    v=c.blocks(data,np.array([1,0,1,0],bool),np.ones(4,bool),50,101)
    np.testing.assert_array_equal(v,[[1,0,1,0],[0,1,0,0],[0,0,0,1]])
    ratio=c.ratios(v)
    assert ratio["f1"][0]==pytest.approx(2/3) and np.isnan(ratio["precision"][2])


def test_paired_blocks():
    a=np.array([[4,1,2,3],[5,2,1,5]])
    b=a+np.array([1,0,-1,0])
    rng=np.random.default_rng(14)
    vals=list(c.paired(dict(original=a,recovery=b,of=b),rng,1000))
    assert len(vals)==10
    assert all(v["lo"]==v["hi"]==v["delta"]==0 for v in vals if v["against"]=="of")
    assert vals[0]["lo"]>0
    assert vals[1]["delta"]==pytest.approx(2/12)
    assert vals[4]["delta"]==pytest.approx(-2/12)


def test_unordered_closure(tmp_path):
    path=tmp_path/"groups"
    path.write_text("g: b a d\nh: c\n")
    ids=dict(a=0,b=1,c=2,d=3)
    keys,labels=c.from_groups(path,ids,dict(a=1,b=2,c=3,d=1))
    assert list(keys)==[1,7] and list(labels)==[0,0,1,0]
