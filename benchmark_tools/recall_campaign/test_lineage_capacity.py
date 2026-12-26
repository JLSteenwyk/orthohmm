import numpy as np

from lineage_capacity import partition,questions


def test_ancestors_are_transitive():
    groups = np.array([6,0,4,1,6])
    merged = partition(groups,np.array([1,7]))
    assert len(set(merged[[0,1,2,4]]))==1 and merged[3]!=merged[1]
    assert len(set(partition(groups,np.array([],int))))==4


def test_tied_and_conflicting():
    z = {k:np.array([True,True,False]) for k in ("prior","direct","rbh","rivals")}
    z.update({k:np.array([1,1,2]) for k in ("block_rbh","block_prior","block_direct","members","larger","smaller")})
    z.update(raw=np.array([1.,0.,1.]),centered=np.array([-1.,.1,0.]))
    out = dict(questions(z))
    assert out["all"].all() and not out["both"].any()
    assert list(out["raw_opposed"])==[True,False,False]
    assert list(out["centered_only"])==[False,True,False]
