import pytest

import joint_certificate as audit
import joint_targets as joint
from validation_register import records


def test_distinct_opportunities_and_smoothing():
    hits = dict(candidate=(1, 2), connected=(0, 1))
    unit = dict(tp=3, fp=1, fn=4, divisor=1, all_eligible=3)
    avail = {("candidate", "of_only"): 1, ("candidate", "neither"): 1,
             ("connected", "of_only"): 0, ("connected", "neither"): 1}
    for i, name in enumerate(joint.RULES):
        count, rates = joint.historical("SwissTrees", [(unit, hits)], i, hits)
        assert count == (1 if i == 0 else 3)
        assert rates[0] == round((5+count)/(8+count), 8)
        assert rates[1] == round((5+count)/11, 8)
        n, values = audit.rescore("SwissTrees", [(unit, avail)], hits, name)
        assert n == count
        assert values == pytest.approx(rates, abs=1.e-14)


def test_rank_tie_holds_nine_other_scores():
    panel = {(i,): {"X_F1": n} for i, n in enumerate((4, 9, 7, 6, 5, 5, 2, 1, 3, 0))}
    assert audit.midrank(panel, 0, "X", 5) == 5
    assert audit.midrank(panel, 0, "X", 9) == 1.5
    assert audit.midrank(panel, 0, "X", 10) == 1


@pytest.mark.parametrize("required", [None, (), ("connected",), ("weak", "earlier_partition")])
def test_joint_goals_and_infeasible_subsets(required):
    profiles, by_set = [], {}
    for mask in range(128):
        members = frozenset(joint.selected(mask))
        flag = required is not None and set(required) <= members
        profiles.append(dict(layer=str(mask), rule="all_missed", minimum=int(flag)))
        by_set[members] = dict(minimum=flag)
    a = joint.needed(profiles, "all_missed", "minimum")
    assert a == audit.assessment(by_set, "all_missed", "minimum")
    assert a["fewest"] == (None if required is None else len(required))
    assert a["passing"] == (0 if required is None else 2**(7-len(required)))
    with pytest.raises(ValueError, match="Incomplete"):
        joint.needed(profiles[:-1], "all_missed", "minimum")


def test_inconsistent_omission_fails():
    keys = [frozenset(joint.selected(mask)) for mask in range(128)]
    block = {k: dict(g="weak" not in k) for k in keys}
    with pytest.raises(ValueError, match="Full"):
        audit.assessment(block, "all_missed", "g")
    block[keys[-1]]["g"] = True
    with pytest.raises(ValueError, match="Contradictory"):
        audit.assessment(block, "all_missed", "g")


def test_independent_counts_and_zero_case():
    for ep in joint.ENDPOINTS:
        units = audit.counts(ep)
        groups = joint.history(ep)
        audit.check_scope(ep, units)
        for rule, which in zip(joint.RULES, (0, 1), strict=True):
            for selection in ((), joint.CLASSES):
                number, ref = audit.rescore(ep, units, selection, rule)
                count, estimate = joint.historical(ep, groups, which, selection)
                assert count == number
                assert ref == pytest.approx(estimate, abs=1e-12)
                if not selection:
                    old, = records("R668_scores", endpoint=ep, configuration="OrthoHMM2-Phy", arm="recovery")
                    assert count == 0
                    assert ref == pytest.approx([float(old[k]) for k in audit.M], abs=1e-12)
