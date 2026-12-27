import numpy as np
import pytest
from expansion_official import check_calls,expected


@pytest.mark.parametrize("field,bad",[
    ("cell","expanded_phy"),("endpoint","VGNC"),("unit","membership"),
    ("source_sha","other"),("predicted_cross_species_pairs","19"),("pairs_outside_final_groups","1")])
def test_native_identity_not_closure(field,bad):
    data = [dict(cell="original_phy",endpoint=k,source_sha="base",unit="native",
            predicted_cross_species_pairs="18",pairs_outside_final_groups="0")
            for k in ("VGNC","TreeFam-A","SwissTrees")]
    assert len(expected(data,"base",18))==3
    data[-1][field] = bad
    with pytest.raises(ValueError):
        expected(data,"base",18)


def test_pair_events_before_satellite_filter():
    seeds = np.array([1,1,1,2])
    roots = np.array([4,4,3,5])
    outside = check_calls(seeds,roots,np.array([1,2,6]))
    assert outside==2
    data = [dict(cell="original_phy",endpoint=k,source_sha="base",unit="native",
            predicted_cross_species_pairs="3",pairs_outside_final_groups="2")
            for k in ("VGNC","TreeFam-A","SwissTrees")]
    assert len(expected(data,"base",3,outside))==3
    with pytest.raises(ValueError):
        expected(data,"base",3,1)
    with pytest.raises(ValueError):
        check_calls(seeds,roots,np.array([3]))
