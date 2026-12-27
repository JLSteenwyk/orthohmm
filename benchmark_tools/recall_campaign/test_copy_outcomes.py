import numpy as np
import pytest

import copy_outcomes as study


def test_guide_ignores_order_and_unary_nodes_after_projection(tmp_path):
    path = tmp_path / "tree"
    path.write_text("(((a,b),extra),(d,c));")
    assert study.clades(path, set("abcd"), True) == {frozenset("ab"), frozenset("cd")}
    with pytest.raises(ValueError, match="guide"):
        study.clades(path, set("abcd"))
    path.write_text("((a,b),(c,d));")
    assert study.clades(path, set("abcd")) == {frozenset("ab"), frozenset("cd")}


def test_intersections_track_gain_outside_new_region_and_changed_negative_population():
    fixed = (np.array([1,2]), np.array([1,2,3]))
    positive = np.array([1,3,5])
    original = np.array([1,2])
    other = np.array([1,2,4])
    previous = list(study.branch.observe(fixed, positive, original, other))
    now = np.array([2,3,5,6])
    raw = study.distribution(fixed, positive, original, now, previous, 1)
    data = {(r['eligibility'],r['label']):r for r in raw}
    assert data['new','positive']['gained'] == 1
    assert data['outside','negative']['gained'] == 1
    assert data['outside','positive']['gained'] == 1
    assert data['joint','positive']['lost'] == 1
    with pytest.raises(ValueError, match="R788b"):
        list(study.distribution(fixed, positive, original, now, previous, 2))


def test_movement_and_abstention_do_not_fill_precision():
    assert study.movement({0,1,2}, {0,2,4}, {0,1,3,4}) == dict(
        retained_tp=1, retained_fp=1, added_tp=1, added_fp=1, lost_tp=1, removed_fp=0)
    row = study.outcome("no_eligible_markers", None, None, ({"a","b"}, set(), []))
    assert row["precision"] is row["recall"] is None
    assert row["attempt_f1"] == row["attempt_recall"] == 0.
    with pytest.raises(ValueError):
        study.outcome("failed", None, None, ())
