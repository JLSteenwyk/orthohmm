import pytest
import stage_ledger as sl


@pytest.mark.parametrize("args",[(5,5,5,1,0),(5,4,4,2,2),(5,2,0,3,1),(5,3,2,0,-1)])
def test_rejects_impossible_changes(args):
    with pytest.raises(ValueError):
        sl.balance(*args)


def test_point_paths_and_negative_sets():
    for e,data in sl.group().items():
        parts,omissions = sl.endpoint(e,data)
        early = [s for s in parts if s["product"]=="evidence"]
        assert len(early)==22 and all("precision" not in v for v in early)
        assert parts[-1]["previous"]=="final" and parts[-2]["previous"]=="seq"
        assert int(omissions["final_misses"])==parts[-1]["missing"]
        data["R644c_origins"][0]["still_missing"] = "999999"
        with pytest.raises(ValueError):
            sl.endpoint(e,data)


def test_negative_observations_do_not_double_count():
    assert sl.balance(None,10,8,3,1)==7
    assert sl.product("OrthoBench","events")=="candidate repeated"
    assert sl.product("VGNC","seq_recovery")=="membership"
    assert sl.product("VGNC","phy_recovery")=="native"
