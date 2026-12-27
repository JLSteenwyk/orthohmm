import pytest
from expansion_marker_support import coverage,induced,topology,validate


def test_rerooting_is_not_a_changed_unrooted_split():
    left = {3,12}
    right = {3,7}
    results = list(topology(4,left,right,[6,5,5,6],[5]*4))
    assert len(results)==6
    assert results[0]["fraction_different"]==.5 and results[1]["fraction_different"]==0
    assert results[1]["shared"]==1
    assert induced({3,7,15},15)==induced({3,7},15)


def test_common_coverage_and_rooted_structure():
    x = {3,7,15}
    y = {3,12,15}
    result = list(topology(5,x,y,[4,5,5,6,1],[4]*5))
    assert [s["retained"] for s in result]==[5,5,4,4,4,4]
    assert result[1]["symmetric_difference"]==2 and result[-1]["symmetric_difference"]==0
    for clades in ({3,6},{3},{3,15}):
        with pytest.raises(ValueError):
            validate(4,clades)


def test_marker_occupancy_includes_sparse_placements():
    data = [dict(members="0x1e",taxa=4,columns=100,residues=300,placement=0,gene_set="a"),
            dict(members="0x3",taxa=2,columns=200,residues=300,placement=1,gene_set="b")]
    counts,r = coverage(data,5,3)
    assert counts==[1,2,1,1,1] and r["unshared_taxon_pairs"]==3
    assert r["residue_fraction"]==.4
    with pytest.raises(ValueError):
        coverage(data[:1],5,3)
    with pytest.raises(ValueError):
        coverage([data[0],dict(data[1],placement=0)],5,3)
