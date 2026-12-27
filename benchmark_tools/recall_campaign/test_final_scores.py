import pytest
import final_scores as f


def test_reference_panels_and_counterfactual_ties():
    data = f.panels()
    long,short = f.summaries(data)
    assert len(long)==50 and len(short)==10
    assert all(r["d_f1"]==0 for r in long if r["mode"] not in f.ARMS)
    assert len(list(f.targets(data)))==14
    name = f.ARMS[1]
    p = min(data[tag][name]["VGNC"][0] for tag in ("historical","control"))-1e-12
    r = data["recovery"][name]["VGNC"][1]
    data["recovery"][name]["VGNC"] = (p,r,2*p*r/(p+r))
    with pytest.raises(ValueError,match="Point regression"):
        list(f.targets(data))


def test_rank_orientation():
    target = next(r for r in f.targets(f.panels()) if r["metric"]=="mean_rank")
    assert not target["met"] and target["margin_to_goal"]==3-target["recovery"]
    with pytest.raises(ValueError,match="Contradictory"):
        f.check("False",True)
    with pytest.raises(ValueError,match="Contradictory"):
        f.check("nan",0.)
