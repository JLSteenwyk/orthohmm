import numpy as np
import pytest
from copy_decision import Cover,marks


def test_orphans_and_missing_genes():
    g = np.array([0,0,1,1,2,3])
    p = np.array([2,3,8,9,29])
    m = Cover(g,p)
    red = np.array([True,False,False,False,False])
    assert m.decision(red,True)[1].tolist()==[False,True,True,True,True]
    yes,flag = m.decision(red,False)
    assert flag.tolist()==[False]*4+[True]
    assert m.project(g,yes).tolist()==[0,0,1,1,2,2]
    red[1] = True
    assert m.decision(red,True)[1].tolist()==flag.tolist()
    with pytest.raises(ValueError):
        Cover(g,np.array([2,3]))
    with pytest.raises(ValueError):
        Cover(g,np.array([2,9,13]))


def test_require_distinct_supporting_species():
    z = {k:np.ones(4,bool) for k in ("unpaired","outside","linear","product","preference",
                                     "strict","consistent","over_both")}
    z.update(link=np.array([1,1,2,2]),species=np.array([4,4,5,3]),
             anchor=np.zeros(4),alternative=np.array([1e-6,1e-6,1e-6,1e-4]))
    a = dict(marks(z,np.array([1,2,3])))
    assert list(a["linear:any:strong:once"])==[True,True,False]
    assert list(a["both:external:moderate:twice"])==[False,True,False]
    assert not a["product:any:strong:twice"].any()
