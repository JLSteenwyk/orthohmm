import numpy as np
import pytest
from marker_profiles import masked,propose,formation


def test_no_duplicate_taxa_no_ties_and_length_guard():
    sp = np.array([0,0,1,2,0,1,2])
    g,ids = masked([[0,1,2],[3,4],[5],[6]],sp)
    assert [p.tolist() for p in g]==[[2],[3,4],[5],[6]]
    assert ids==[0,1,2,3]
    values = dict(nearest=np.array([1,0,3,2]),e=np.zeros(4),
                  gap=np.array([.15,.15,1.,1.]),length=np.array([50,100,49,100]))
    assert propose(values)==[(0,1)]
    values["e"][0] = 1e-4
    assert not propose(values)
    values["e"][0] = 0.
    values["gap"][0] = 0.
    assert not propose(values)
    lengths = np.full(len(sp),50)
    sets,used,stats = formation(g,sp,lengths,[(0,1)])
    assert len(sets)==1 and used==[0] and stats["cuts"]==1
    with pytest.raises(ValueError):
        formation(g,sp,lengths,[(0,1),(2,1)])
    with pytest.raises(ValueError):
        formation(g,sp,lengths,[(0,2)])
