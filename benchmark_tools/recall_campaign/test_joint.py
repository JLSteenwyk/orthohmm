"""Safety checks for partitions, competition, and combining evidence channels."""
import numpy as np
import pytest

from clades import prep, assign, Policy
from competition import rivals
from root_overlap import depth
from satellite_vote import assignment


def test_conflicting_reciprocals_reject_otherwise_valid_bridge():
    sp=np.array([0,1,2,2])
    a,b=np.array([0,1,0]),np.array([1,2,3])
    w=np.array([[4,.8,0,0,0,4],[2,.7,0,0,0,2],[1,.3,0,0,0,1]])
    state=prep(sp,np.arange(4),a,b,w,np.ones(3))
    assert assign(state,Policy("veto"))==[(0,1)]
    assert assign(state,Policy("open",conflict=np.inf))==[(0,1,2)]
    assert assign(state,Policy("dense",conflict=np.inf,voters=1))==[(0,1)]


def test_rivals_exclude_partner_and_nonoverlapping_taxa():
    m=np.array([[1],[2],[6],[8]],np.uint64)
    z=rivals(np.array([0,0,0]),np.array([1,2,3]),np.array([4.,2.,6.]),m)
    assert np.array_equal(z,np.array([.5,-1.,1.]))


def test_depth_counts_distinct_conflicting_taxa_only():
    original=np.array([0,0,0,0,1])
    groups=np.array([2,2,3,3,4])
    taxa=np.array([1,1,1,2,1])
    assert [list(a) for a in depth(original,groups,taxa)]==[[1,0],[2,1],[2,1]]
    with pytest.raises(ValueError):
        depth(original,np.zeros(5,int),taxa)


def test_satellite_assignment_preserves_root_splits():
    original=np.array([0,0,0,1,1])
    labels=np.array([-1,0,1,1,-1])
    assert list(assignment(original,labels,np.array([True,False])))==[0,0,4,5,1]


def test_combined_channels_must_match_exactly():
    from combine_seeds import distinct
    x,y,s=np.array([2,1]),np.array([1,0]),np.array([.7,.9])
    merged=distinct(3,[(x,y,s),(x,y,s)])
    assert all(np.array_equal(a,b) for a,b in zip(merged,(x,y,s)))
    with pytest.raises(ValueError):
        distinct(3,[(x,y,s),(x,y,s+.01)])
