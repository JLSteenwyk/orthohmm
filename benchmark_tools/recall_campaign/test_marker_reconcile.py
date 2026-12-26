from types import SimpleNamespace
import numpy as np
from marker_reconcile import outcome,classes


def test_whole_outcome_includes_calls_and_membership():
    d = SimpleNamespace(ids=dict(a=0,b=1,c=2),n=3)
    pairs = (("a","b"),("a","c"))
    obj = SimpleNamespace(root_groups=(("b","a"),("c",)),ortholog_pairs=pairs)
    a,b = outcome(d,list("abc"),obj)
    assert a.tolist()==[0,0,2] and b.tolist()==[1]
    altered = a,np.empty(0,np.int64)
    other = np.array([0,0,0],np.int32),b
    assert classes([(a,b),altered,other,(a.copy(),b.copy()),altered])==[0,1,2,0,1]
