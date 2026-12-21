import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from audit_transfer import check_scores
from replay_ygob import assess, HOGS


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

    def test_rescore_root_hogs_and_reject_stale_assessment(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            hogs = root/"orthohmm_phylogeny"/HOGS
            hogs.parent.mkdir()
            header = "root_hog\tsource_family\tgenes\n"
            hogs.write_text(header+"h1\tf\ta,b,c,x\nh2\tf\td\n")
            before = dict(metrics=dict(f1=1., precision=1., recall=1.))
            args = ("ygob", root, dict(before=before), (self.pillars, self.genes))
            scores = check_scores(*args, create=True)
            self.assertEqual(scores, check_scores(*args))
            self.assertAlmostEqual(scores["delta"]["f1"], -.6)
            hogs.write_text(header+"h1\tf\ta,b,x\nh2\tf\tc,d\n")
            with self.assertRaisesRegex(ValueError, "differs"):
                check_scores(*args)
            hogs.write_text(header+"h1\tf\ta,b\nh2\tf\tc,d\n")
            with self.assertRaisesRegex(ValueError, "universe"):
                check_scores(*args)
