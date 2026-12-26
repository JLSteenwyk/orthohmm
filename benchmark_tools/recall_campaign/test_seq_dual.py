import numpy as np
import pytest

from seq_dual import dual,stable


def test_independent_means_two_sources_not_two_genes():
    g = np.array([0,0,1,1])
    sp = np.arange(4)
    f = dict(taxon=np.array([0,0]),key=np.array([1,1]),gap=np.ones(2),
             score=np.ones(2),ratio=np.ones(2),e=np.zeros(2),fraction=np.ones(2),
             reciprocal=np.zeros(2,bool),old_hits=np.zeros(2))
    assert dual(g,sp,f)[2]==0
    f["taxon"][1] = 1
    assert dual(g,sp,f)[1:]==(4,1)


def test_merge_does_not_alter_prior_decisions():
    x = dict(keys=np.array([1]),groups=np.array([0,0,1]),evidence=np.ones((1,3)))
    y = dict(keys=np.array([1,2]),groups=np.zeros(3),evidence=np.ones((2,3)))
    assert stable(x,y,3)==1
    y["evidence"][0,0] = 0.
    with pytest.raises(ValueError):
        stable(x,y,3)
