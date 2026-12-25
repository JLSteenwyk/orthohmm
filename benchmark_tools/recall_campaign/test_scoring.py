import numpy as np
import pytest

from reference import Reference, packed, contains
from scores import Outcome, paired, group_stats
from search_trace import occurrences, hit_trace


def test_alias_missing_and_within_species():
    ref = Reference("SwissTrees", [("a", 0, -1, True, False), ("a", 0, 1, True, False),
                    ("a", 1, 2, True, True), ("b", 0, 2, False, True)], np.array([0, 0, 1]))
    out = Outcome(ref, groups=np.array([0, 0, 0]))
    assert out.summary["tp"] == out.summary["fp"] == 1
    assert out.summary["fn"] == 2 and out.summary["fpr"] == 1
    assert out.score[0] == round((3/5 + 2/5)/2, 8)
    assert out.score[1] == round((3/7 + 2/4)/2, 8)
    assert paired(ref, out, out, reps=8) == [[0, 0, 0]] * 2


def test_vgnc_opportunity_and_eligible_negatives():
    ref = Reference("VGNC", [("x", 0, 1, True, False)], np.array([0, 1, 0, 1, 2]))
    ref.vgnc = {0: "x", 1: "x", 2: "y", 3: "y", 4: "z"}
    ref.species_labels = {0: {"x", "y"}, 1: {"x", "y"}, 2: {"z"}}
    out = Outcome(ref, groups=np.zeros(5, int))
    assert out.fp == {(0, 3), (1, 2)}
    assert out.score[0] == 1/3
    before = Outcome(ref, pairs=np.array([], np.int64))
    assert out.change(before)["marginal_precision"] == 1/3
    assert before.change(out)["removed_fp"] == 2
    assert before.change(out)["marginal_precision"] is None


def test_group_scorer_ignores_uncertain_only_per_reference():
    ref = Reference("OrthoBench", [("x", 0, 1, True, False), ("y", 2, 3, True, False)],
                    np.arange(5))
    ref.groups = {0: {0, 1}, 1: {2, 3}}
    ref.excluded = {0: {4}, 1: set()}
    ref.selected = set(range(4))
    a = Outcome(ref, groups=np.array([0, 0, 1, 1, 0]))
    b = Outcome(ref, groups=np.array([1, 1, 0, 0, 0]))
    assert a.score == (1, 1, 1)
    assert b.change(a)["added_fp"] == 2 and b.change(a)["lost_tp"] == 0
    assert b.score[0] == .5


def test_pair_keys_include_last_and_distinct_cross_species():
    keys = packed(np.array([2, 3]), np.array([1, 0]), 4)
    assert keys.tolist() == [6, 3]
    assert contains(np.sort(keys), np.arange(8)).tolist() == [False]*3+[True, False, False, True, False]
    s = group_stats(np.array([0, 0, 0, 1]), np.array([0, 1, 0, 1]))
    assert s["all_pairs"] == 3 and s["cross_pairs"] == 2 and s["cross_coverage"] == .75


def test_phase_a_occurrences_with_repeats_and_unknown():
    flat = np.array([0, 0, 0, 0, 0, 20, 0], np.uint8)
    sample = (flat, np.array([0]), np.array([7]))
    pairs = np.array([[0, 0], [0, 0]], np.int32)
    assert occurrences(*sample, *sample, pairs, np.array([2]), 2).tolist() == [[4, 4], [4, 4]]
    assert occurrences(*sample, *sample, pairs, np.array([2]), 1).tolist() == [[4, 0], [4, 0]]


def test_checkpoint_resolution_and_thresholds(tmp_path):
    for key, arr in {"queries": [0, 0, 0, 1, 2], "targets": [0, 2, 1, 0, 0],
                     "scores": [9., 5., 5., 6., 7.]}.items():
        np.save(tmp_path / ("hit_" + key + ".npy"), np.array(arr))
    x, y = np.array([0, 0, 2, 1]), np.array([1, 2, 0, 2])
    trace = hit_trace(tmp_path, np.array([0, 1, 1]), x, y)
    assert trace["found"].tolist() == [5., 5., 7., -1.]
    assert trace["winner"].tolist() == [False, True, True, False]
    assert trace["threshold"].tolist() == [6., np.inf, 6.]
