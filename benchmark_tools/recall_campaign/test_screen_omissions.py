import pytest

import screen_omissions as so


def point(p, f):
    return p, p*f/(2*p-f), f


def profile(p=.7, f=.7):
    return dict.fromkeys(so.ENDPOINTS, point(p, f))


def test_ties_do_not_use_omitted_labels():
    target = profile()
    okay = profile(.8, .8)
    p_loss = {**okay, "VGNC": point(.6999999999999998, .72)}
    f_loss = {**okay, "VGNC": point(.8, .6)}
    rejected = {**okay, "SwissTrees": point(.6, .72)}
    rows = list(so.describe([target, okay, p_loss, f_loss, rejected], target, ["VGNC"]))
    all_pass, top = rows
    assert (all_pass["full_vectors"], all_pass["visible_vectors"], all_pass["pass_all"]) == (4, 2, 2)
    assert (top["full_vectors"], top["visible_vectors"], top["pass_all"]) == (3, 1, 1)
    assert top["fail"] == 2 and top["both"] == 0
    assert top["worst_dP"] < 0


def test_omitting_all_qfo_is_a_single_decision():
    target = profile()
    example = {**target, "SwissTrees": point(.6, .7), "TreeFam-A": point(.8, .6)}
    passed, _ = so.describe([example], target, so.MASKS["QfO"])
    assert passed["any_P_loss"] == passed["any_F1_loss"] == passed["both"] == passed["fail"] == 1
    assert passed["pass_all"] == 0


@pytest.mark.parametrize("mask", [(), so.ENDPOINTS, ("typo",)])
def test_invalid_mask(mask):
    with pytest.raises(ValueError, match="mask"):
        list(so.describe([profile()], profile(), mask))


def test_reference_is_not_rounded_or_averaged():
    arm = "OrthoHMM2-Seq"
    refs = {n: {arm: profile()} for n in so.REFERENCES}
    refs["historical"][arm]["VGNC"] = point(.7000000000000001, .7)
    refs["R134-supported"][arm]["TreeFam-A"] = point(.8, .8)
    data = [profile(), profile(.75, .75), profile(.8, .8)]
    counts = dict(any=3, initial_point=2, all_point=1)
    out = list(so.audit(data, "seq", refs, counts))
    assert len(out) == 28
    assert [r["fail"] for r in out if r["omitted"] == "QfO" and r["subset"] == "pass"] == [1, 2]
    with pytest.raises(ValueError, match="R646"):
        list(so.audit(data, "seq", refs, dict(counts, all_point=3)))


def test_only_complete_unique_trials(monkeypatch):
    inputs = [dict(scope="pre", screen="R000", screen_sha="a", scores_sha="a", arms=2),
              dict(scope="qfo_conditional")]
    refs = {r: {} for r in so.REFERENCES}
    monkeypatch.setattr(so, "digest", lambda p: "a")
    fake = [("seq", str(i), profile()) for i in range(2)]
    monkeypatch.setattr(so, "trials", lambda *a: fake)
    assert so.vectors(inputs, refs) == {"phy": [], "seq": [profile()]}
    fake[1][2]["VGNC"] = (*point(.7, .7)[:2], .69)
    with pytest.raises(ValueError, match="Identical"):
        so.vectors(inputs, refs)
    inputs[0]["screen_sha"] = "bad"
    with pytest.raises(ValueError, match="Changed screen"):
        so.vectors(inputs, refs)
