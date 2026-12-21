from types import SimpleNamespace
import unittest

from tree_pilot import summarize_calls


def result(*calls):
    return SimpleNamespace(ortholog_pair_confidence=calls,
                           ortholog_pairs=[c[:2] for c in calls],
                           root_groups=[["a", "b"], ["c"]])


class TestTreePilot(unittest.TestCase):
    def test_separate_pair_changes_and_retained_confidence_changes(self):
        ref = result(("a", "b", "high"), ("a", "c", "medium"))
        trial = result(("a", "b", "medium"), ("b", "c", "high"))
        trial.root_groups = [["c"], ["b", "a"]]
        self.assertEqual(summarize_calls(ref, trial), dict(
            pairs=2, lost=1, added=1, confidence_changes=1, same_groups=True))
        trial.root_groups = [["a"], ["b", "c"]]
        self.assertFalse(summarize_calls(ref, trial)["same_groups"])

    def test_incomplete_calls(self):
        ref = result(("a", "b", "high"))
        for pairs in ([], [("a", "c")], [("a", "b"), ("a", "b")]):
            trial = result(("a", "b", "high"))
            trial.ortholog_pairs = pairs
            with self.assertRaisesRegex(ValueError, "Incomplete"):
                summarize_calls(ref, trial)
