import unittest
from unittest.mock import patch

from replay_ygob import assess


class YgobChecks(unittest.TestCase):
    def setUp(self):
        self.pillars = {"p1": ["a", "b"], "p2": ["c", "d"]}
        self.genes = set("abcdx")
        self.groups = {"h1": ["a", "b", "c", "x"], "h2": ["d"]}

    def test_projection_counts_and_coverage(self):
        result = assess(self.groups, self.pillars, self.genes)
        self.assertEqual(result["counts"], {"tp": 1, "fp": 2, "fn": 1})
        self.assertEqual(result["metrics"], dict(f1=0.4, precision=1/3, recall=0.5))
        self.assertEqual(result["excluded_predicted_genes"], 1)
        self.assertEqual(result["reference_gene_coverage"], 1.0)

    def test_missing_even_unscored_genes_or_duplicate_prediction_rejected(self):
        for last in (["d"], ["d", "x", "b"]):
            groups = {"h1": ["a", "b", "c"], "h2": last}
            with self.assertRaises(ValueError):
                assess(groups, self.pillars, self.genes)

    def test_disagreement_rejected(self):
        with patch("replay_ygob.enumerated_counts", return_value=dict(tp=1, fp=0, fn=1)):
            with self.assertRaisesRegex(ValueError, "enumeration"):
                assess(self.groups, self.pillars, self.genes)
