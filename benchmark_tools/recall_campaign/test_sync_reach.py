import numpy as np
import pytest

import sync_reach as sr


def obs(*pairs, n=6):
    return dict(keys=np.array([n*a+b for a,b in pairs],np.int64),
                anchored=np.zeros(len(pairs),bool),support=np.full(len(pairs),3,np.uint16))


def test_candidate_split_and_overlapping_species_excluded():
    # Sources 0 and 1 share species 1. Source 3 has an earlier split.
    sp = np.array([0,1,1,2,3,4])
    g = np.array([0,0,1,2,3,4])
    can = np.array([0,0,1,2,3,3])
    src = sr.sources(sp,g,g,can)
    owner, contacts, new, n = sr.propose(src,obs((0,2),(0,3),(0,4),(1,3),(4,5)))
    assert n==2 and contacts.tolist()==new.tolist()==[2]
    assert owner.tolist()==[0,1,0,3,4]


def test_symmetric_tie_abstains_and_no_emergency_choice():
    g = np.arange(6)
    src = sr.sources(g,g,g,g)
    owner, contacts, _, n = sr.propose(src, obs((0,1),(0,2),(1,3),(4,5)))
    assert n==4 and len(contacts)==4
    assert owner.tolist()==[0,1,2,3,4,4]
    assert np.array_equal(sr.propose(src,obs())[0],g)
    with pytest.raises(ValueError,match="Non-disjoint"):
        sr.matched(6,np.array([0,0]),np.array([1,2]))
