import pytest

import copy_guides as g


def inputs():
    return [dict(policy=p,partition=p,markers=25,marker_sha=letter,n=8,trees=4,merges="m")
            for letter,pair in zip(("a","b"),zip(*g.PAIRS)) for p in pair]


def test_swap_pairs_hold_medium_constant():
    plans = list(g.plans(inputs()[::-1]))
    assert plans[0]["parent"]==plans[0]["source"]=="R661"
    assert [(x["parent"],x["source"]) for x in plans[1:]] == [
        ("R661","R798"),("R797","R799"),("R798","R661"),("R799","R797")]
    assert all(x["home_markers"] != x["donor_markers"] for x in plans[1:])


@pytest.mark.parametrize("change",[
    {"markers":24}, {"marker_sha":"b"}, {"partition":"no_medium"}, {"policy":"extra"}])
def test_incomplete_design_rejected(change):
    rows = inputs()
    rows[0].update(change)
    with pytest.raises(ValueError):
        list(g.plans(rows))


def test_positive_control_protects_confidence(tmp_path):
    a,b = tmp_path/"orig",tmp_path/"test"
    for p in [a/"out",b]:
        (p/g.PHY).mkdir(parents=True)
        (p/g.WORKING).mkdir()
        for name in g.phy.FILES[1:]:
            (p/g.PHY/name).write_text(name)
        (p/g.WORKING/g.src.CLUSTERS).write_text("sample")
    assert g.identity(b,a,"R819")==dict(same_files=6,tested_files=6)
    (b/g.PHY/g.phy.FILES[2]).write_text("different")
    with pytest.raises(ValueError,match="control"):
        g.identity(b,a,"R819")
    assert g.identity(b,a,"R820")["same_files"]==5
