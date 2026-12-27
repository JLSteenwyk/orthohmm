import pytest
from expansion_official import expected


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
