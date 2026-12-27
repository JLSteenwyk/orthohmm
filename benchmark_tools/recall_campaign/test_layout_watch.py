import numpy as np
from layout_watch import agreement


def test_check_invertible_and_noninvertible_changes():
    s = np.array([2.,3.,4.])
    n = np.array([1.,1.,1.])
    ref = agreement(s,n,dict(scale="",norm="",raw=""))["hashes"]
    assert not agreement(s,n,ref)["absent"]
    n[1] = np.nextafter(1.,0.)
    r = agreement(s,n,ref)
    assert r["absent"]==["norm"] and r["invalid"]==1
    n[1] = 2.
    r = agreement(s,n,ref)
    assert r["absent"]==["norm","raw"] and not r["invalid"]
