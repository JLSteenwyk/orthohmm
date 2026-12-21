from types import SimpleNamespace
import unittest

import numpy as np

from audit_routes import MISSES, check_counts, marker_coverage
from candidate_ranks import contrast
from simulation_routes import routes


class RouteChecks(unittest.TestCase):
    def test_lower_cap_checks_prefix_and_tracks_queries_with_no_hits(self):
        original = SimpleNamespace(query_indices=np.array([0, 0, 2, 2, 2, 3]),
                                   target_indices=np.array([1, 0, 2, 0, 1, 2]),
                                   scores=np.arange(6, dtype=float),
                                   evalues=np.array([1e-4, 1e-5, 1e-6, 1e-7, 1., 1.]))
        reduced = SimpleNamespace(**{k: v[[0, 2, 5]] for k,v in vars(original).items()})
        self.assertEqual(contrast(original, reduced, 4, 1), {
            "candidates": 6, "skipped": 3, "hits": 3, "lost": 2,
            "queries_losing_hits": 2, "queries_losing_all": 1})
        reduced.target_indices[0] = 0
        with self.assertRaisesRegex(ValueError, "Non-prefix"):
            contrast(original, reduced, 4, 1)

    def test_direct_hit_is_neither_required_nor_sufficient(self):
        truth = {("a", x) for x in "bcdefg"}
        hits = {("a", "b"), ("a", "e")}
        searched = hits | {("a", "f")}
        families = ["abcd", "efg"]
        calls = {("a", "b"), ("a", "c"), ("b", "d")}
        result = routes(truth, searched, hits, families, calls)
        self.assertEqual([result[k] for k in MISSES], [1, 1, 1, 1])
        self.assertEqual(result["indirect_tp"], 1)
        self.assertEqual(result["together"], 3)
        expected = dict(tp=2, fp=1, fn=4)
        check_counts(result, expected)
        with self.assertRaises(ValueError):
            check_counts(dict(result, within_family=0), expected)
        with self.assertRaises(ValueError):
            routes(truth, searched, hits, families, calls | {("d","e")})
        with self.assertRaises(ValueError):
            routes(truth, set(), hits, families, calls)

    def test_failure_is_not_zero_recall(self):
        result = routes({("a","b")}, set(), set(), ["ab"], None)
        self.assertEqual(result, dict(truth=1, searched=0, hits=0, together=1))

    def test_disconnected_or_multicopy_marker(self):
        owners = dict(a="x", b="y", c="z", d="z")
        self.assertEqual(marker_coverage(["ab","cd"], owners, {"x","y"})["internal_single_copy"], 1)
        self.assertEqual(marker_coverage(["acd","b"], owners, {"x"})["bridges"], 1)
        with self.assertRaises(ValueError):
            marker_coverage(["ab","cd"], owners, {"x"})
