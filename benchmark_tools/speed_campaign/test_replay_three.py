from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from audit_transfer import check_scores
from replay_three import assess, assessment, CLUSTERS, PHY
from benchmark_tools.audit_three_kingdoms_pair_counts import count


class MarkerChecks(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.reference = self.root/"reference"
        self.reference.write_text("a b c\nd e\n")
        self.groups = self.root/CLUSTERS
        self.groups.parent.mkdir()
        self.groups.write_text("a b d x y\nc\ne\n")
        self.genes = set("abcdexy")
        self.before = count(self.reference, self.groups)

    def test_restrict_pairs_to_reference_genes(self):
        scores = assess(self.reference, self.groups, self.genes, self.before)
        self.assertEqual(scores["true_positive_gene_pairs"], 1)
        self.assertEqual(scores["false_negative_gene_pairs"], 3)
        self.assertEqual(scores["false_positive_gene_pairs"], 2)
        self.assertAlmostEqual(scores["f_score"], 2/7)
        with self.assertRaisesRegex(ValueError, "count mismatch"):
            assess(self.reference, self.groups, self.genes, dict(self.before, false_positive_gene_pairs=4))
        with self.assertRaisesRegex(ValueError, "universe"):
            assess(self.reference, self.groups, self.genes | {"unscored"}, self.before)
        with self.assertRaisesRegex(ValueError, "Missing BUSCO"):
            self.reference.write_text("a b c\nd e f\n")
            assess(self.reference, self.groups, self.genes, count(self.reference, self.groups))

    def test_change_vs_phy_not_seq_and_detect_changed_counts(self):
        self.groups.write_text("a b c x\nd e y\n")
        report = """reference OGs : 2
reference genes : 5
ref-genes in prediction : 5 (100%)
predicted OGs : 2
TP gene pairs : 4
FP gene pairs : 0
FN gene pairs : 0
precision : 1.0000
recall : 1.0000
F-score : 1.0000
"""
        score = self.root/"busco_score.txt"
        score.write_text(report)
        receipt = dict(before={PHY:self.before})
        result = assessment(self.root, receipt, self.genes, self.reference)
        args = ("three", self.root, receipt, (self.genes, self.reference))
        self.assertEqual(check_scores(*args, create=True), result)
        self.assertEqual(check_scores(*args), result)
        self.assertAlmostEqual(result["delta"]["f_score"], 5/7)
        self.assertEqual(result["delta"]["true_positive_gene_pairs"], 3)
        score.write_text(report.replace("TP gene pairs : 4", "TP gene pairs : 3"))
        with self.assertRaisesRegex(ValueError, "count mismatch"):
            check_scores(*args)
