import numpy as np
import pytest
import marker_resample as m


def test_balanced_whole_marker_draws():
    for n in (4,25,28,200):
        a = m.schedule(n)
        assert a==m.schedule(n) and len(a)==8
        for block in (a[:4],a[4:]):
            assert sorted(sum(block,[]))==list(range(n))
            assert max(map(len,block))-min(map(len,block))<=1
    with pytest.raises(ValueError):
        m.schedule(3)


def test_coverage_guard_respects_occupancy_then_residue_count():
    x = np.array([[1,0,0],[0,9,2],[1,3,1],[1,5,2],[1,5,8]])
    use,restore,missing = m.choose(x,[1,2,3,4])
    assert missing==2 and restore==[3,4] and use.tolist()==[True,False,False,True,True]
    assert m.choose(x,[1])[1:]==([],0)
    with pytest.raises(ValueError):
        m.choose([[1,0]],[])
