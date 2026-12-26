import numpy as np
import pytest

from context_components import atoms, grow, restrictions


def test_moved_partner_and_duplicate():
    # 0-1-2 is one component. Vertex 3 belongs to that group but has no
    # calls. The new tree authorizes 0-2; only this component was extended.
    g = np.array([0,0,0,0,4,4])
    prior = np.array([1,8,29])
    unit = atoms(g,prior)
    assert list(unit)==[0,0,0,3,4,4]
    alt = np.array([1,2,8,16,29])
    roots = np.array([0,0,0,3,0,0])
    active = np.ones(6,bool)
    whole = restrictions(g,prior,alt,roots,active)
    assert list(whole["contained"]) == [False]*4+[True]*2
    m = restrictions(unit,prior,alt,roots,active)
    assert m["retains"].all()
    assert list(m["identical"]) == [False]*3+[True]*3
    omitted = restrictions(unit,prior,alt[:-1],roots,active)
    assert omitted["retains"][:4].all() and not omitted["retains"][4:].any()
    active[4] = False
    excluded = restrictions(unit,prior,alt,roots,active)
    assert not excluded["contained"][4:].any()
    with pytest.raises(ValueError):
        atoms(g,np.array([4]))


def test_grow_ignores_internal_and_counts_transitivity():
    changed,n = grow(np.array([1,1,1,3,3,5]),np.array([2,9,10,23]))
    assert n == 2 and len(set(changed)) == 1
    g = np.array([0,0,0])
    same,n = grow(g,np.array([1,2]))
    assert n == 0 and np.array_equal(same,g)


def test_no_edges():
    g = np.array([0,0,0])
    empty = np.empty(0,np.int64)
    unit = atoms(g,empty)
    m = restrictions(unit,empty,empty,unit,np.ones(3,bool))
    assert m["identical"].all()
