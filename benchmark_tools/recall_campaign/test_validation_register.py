import pytest

import functional_balance as functions
import precision_balance as balance
import validation_register as register


def test_addition_removal_identity():
    x = dict(retained_tp=20, retained_fp=5, added_tp=2, added_fp=2, lost_tp=1, removed_fp=5)
    r = balance.component(42, x)
    assert r["p0"] == 21/31 and r["p1"] == 22/29
    assert r["union_precision"] == 23/35 and r["union_recall"] == 23/42
    assert r["union_precision"] < r["p0"] < r["p1"]
    assert r["p_added_tp"] > 0 > r["p_lost_tp"]
    assert r["p_added_fp"] < 0 < r["p_removed_fp"]
    assert r["r_added_tp"] == 2/42
    assert r["r_lost_tp"] == -1/42
    with pytest.raises(ValueError):
        balance.component(20, x)


def test_smoothing_empty_block():
    empty = dict.fromkeys(register.C, 0)
    r = balance.component(2, empty, prior=2)
    assert r["p0"] == r["p1"] == .5 and r["r0"] == r["r1"] == 1/3
    with pytest.raises(ValueError):
        balance.component(2, empty)


def test_transfer_and_development_are_separate():
    contrasts = list(register.principal())
    assert len(contrasts) == 10
    assert all(not r["precision_loss"] for r in contrasts)
    assert {r["setting"] for r in contrasts if r["n"] is None} == {"VGNC", "TreeFam-A"}
    ob = [r for r in contrasts if r["setting"] == "OrthoBench"]
    assert all(r["raw_addition_ppv"] != r["addition_ppv"] for r in ob)
    transfer = {r["study"]: r for r in register.transfer() if r["mode"] == "phy"}
    assert len(transfer) == 3 and all(r["precision_loss"] for r in transfer.values())
    assert transfer["YGOB"]["precision_high"] < 0 < transfer["TGD"]["precision_high"]


def test_primary_and_stress_arithmetic():
    rows = [*register.principal(), *register.transfer(), *register.simulations(), *register.stress()]
    assert len(rows) == 54
    for r in rows:
        terms = balance.summary(r)
        assert terms["ratios"] > 0
        assert terms["union_recall"] + 1.e-14 >= terms["r1"]
        if r["study"] == "principal" and r["setting"] == "TreeFam-A" and r["mode"] == "phy":
            assert terms["union_precision"] < terms["p0"] < terms["p1"]


def test_invalid_ratios_and_labels():
    with pytest.raises(ValueError):
        register.axis(.9, .8, .1, -.13, -.08)
    with pytest.raises(ValueError):
        register.axis(.9, .8, -.1, None, -.08)
    with pytest.raises(ValueError):
        register.movement(dict(dict.fromkeys(register.C, 3), added_tp=.5))


def test_resampled_fas_is_not_paired_like_go():
    contrasts = list(functions.contrasts())
    assert len(contrasts) == 6
    for r in contrasts:
        assert r["changed_shared"] == 0
        assert r["sampled"] == (r["metric"] == "FAS")
        if not r["sampled"]:
            assert r["retained_sample_component"] == pytest.approx(0)
    bad = dict(register.records("R175_composition", metric="GO")[0], sample="True")
    with pytest.raises(ValueError):
        functions.assess(bad)
