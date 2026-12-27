import numpy as np
import pytest

from orthohmm.search import engine
from orthohmm.search.sequences import SpeciesSequences
from scalar_secondary import analyze,score


def database():
    data = np.random.default_rng(15).integers(0,21,75*246,dtype=np.uint8)
    return SpeciesSequences("input",range(75),data,np.arange(75,dtype=np.int64)*246,
                            np.full(75,246,np.int32))


@pytest.mark.skipif(not engine.is_c_available(),reason="needs C")
def test_repacking_and_regrouping():
    db = database()
    q = np.arange(148,dtype=np.int32)%3
    t = np.arange(148,dtype=np.int32)%75
    a,b = score(db,q,t,"BLOSUM62",1,chunk=2)
    c,d = score(db,q[::-1],t[::-1],"BLOSUM62",1,chunk=1)
    assert np.array_equal(a,b) and np.array_equal(a,c[::-1]) and np.array_equal(c,d)
    assert a[0]>a[3]>0
    assert analyze(db,q,t,a,b,b/246)["examples"]==[]


def test_counts_regrouped_and_original_separately():
    db = database()
    q = np.arange(3)
    x = analyze(db,q,q,np.array([1,3,4]),np.array([1,4,4]),np.array([3,3,4])/246)
    assert [x[k] for k in ("scalar_vs_original","scalar_vs_regrouped","regrouped_vs_original")]==[1,1,2]
    assert len(x["examples"])==2
