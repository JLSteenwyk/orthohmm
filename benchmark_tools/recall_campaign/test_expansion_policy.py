import pytest

from expansion_policy import decompose,verify,A,C


def test_signed_filter_terms():
    d = decompose([11,12,14,16],[10,12,13,18])
    assert d["joint"]==5 and d["root_filter"]==-1 and d["satellite"]==-2
    assert d["family"]==4.5 and d["guide"]==3.5 and d["interaction"]==3
    assert decompose([4,4,5,5],[4,4,5,5])["guide"]==0


def test_native_does_not_force_matching_roots():
    raw = dict(cell=A,event_pairs=100,root_only_pairs=91,delivered_pairs=100,removed_by_detachment=0,
               nested_uncertain=9,outside_delivered_roots=9,event_roots=10,delivered_roots=10,
               spanning_families=2,trees=4,families=7,source_sha="s",event_hash="all",
               delivered_hash="all",root_hash="inside")
    state = dict(groups=10,predicted_cross_species_pairs=100,source_sha="s",pairs_outside_final_groups=9)
    verify(raw,state)
    for bad in (dict(root_only_pairs=90),dict(delivered_hash="inside"),dict(cell=C)):
        with pytest.raises(ValueError):
            verify(dict(raw,**bad),state)
    filtered = dict(raw,cell=C,delivered_pairs=87,removed_by_detachment=4,delivered_roots=12,
                    outside_delivered_roots=0,delivered_hash="selected")
    end = dict(state,groups=12,predicted_cross_species_pairs=87,pairs_outside_final_groups=0)
    verify(filtered,end)
    with pytest.raises(ValueError):
        verify(dict(filtered,removed_by_detachment=5),end)
