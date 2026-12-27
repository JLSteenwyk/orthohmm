import pytest
import product_gaps as g


def test_counterpart_coverage_not_this_partition():
    data = [dict(control="0",recovery="6",external="1",count=5),
            dict(control="0",recovery="7",external="3",count=3),
            dict(control="7",recovery="1",external="7",count=7),
            dict(control="7",recovery="6",external="7",count=11)]
    assert g.losses(data,"recovery","external","inside")==3
    assert g.losses(data,"recovery","external","outside")==5
    assert g.losses(data,"recovery","external","any")==8
    assert g.losses(data,"external","recovery","outside")==7


def test_verify_excludes_same_species_calls():
    yes = [dict(unit="u",cross="0",control="7",recovery="6",external="1",count=5,kind="tp")]
    with pytest.raises(ValueError,match="representation"):
        g.verify(yes,[],[{}]*21,[dict(unit="u",positive=5)])
