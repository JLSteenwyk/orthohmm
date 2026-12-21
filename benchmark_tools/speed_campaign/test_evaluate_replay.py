import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from evaluate_replay import assessment, topology, compare_pairs
from family_sensitivity import sensitivity


class PairTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.left, self.right = Path(temp.name)/"left", Path(temp.name)/"right"
        self.left.mkdir()
        self.right.mkdir()
        self.owners = dict(a="A", b="B", c="C", d="D")
        self.write(self.left, ["ab", "ac", "bc"])

    def write(self, folder, keys, confidence="high"):
        rows = ["gene_a\tspecies_a\tgene_b\tspecies_b"]
        detailed = [rows[0] + "\tconfidence"]
        for a, b in keys:
            rows.append(f"{a}\t{a.upper()}\t{b}\t{b.upper()}")
            detailed.append(rows[-1] + "\t" + confidence)
        (folder/"orthohmm_pairwise_orthologs.tsv").write_text("\n".join(rows)+"\n")
        (folder/"orthohmm_pairwise_orthologs_confidence.tsv").write_text("\n".join(detailed)+"\n")
        (folder/"reconciliation_summary.json").write_text(json.dumps(dict(ortholog_pairs=len(keys))))

    def test_shared_loss_gain_and_independent_confidence_change(self):
        self.write(self.right, ["ac", "ad", "bd"], "medium")
        self.assertEqual(compare_pairs(self.left, self.right, self.owners),
                         dict(shared=1, lost=2, added=2, confidence_changes=1))

    def test_reject_invalid_or_incomplete_tables(self):
        for keys in (["ab", "ab"], ["ab", "ba"], ["ac", "ab"], ["cc"], ["ab", "az"]):
            self.write(self.right, keys)
            with self.assertRaises(ValueError):
                compare_pairs(self.left, self.right, self.owners)
        self.write(self.right, ["ab", "ac"])
        (self.right/"reconciliation_summary.json").write_text('{"ortholog_pairs": 1}')
        with self.assertRaisesRegex(ValueError, "Wrong pair count"):
            compare_pairs(self.left, self.right, self.owners)
        detail = self.right/"orthohmm_pairwise_orthologs_confidence.tsv"
        detail.write_text(detail.read_text().splitlines()[0]+"\n")
        with self.assertRaisesRegex(ValueError, "disagree"):
            compare_pairs(self.left, self.right, self.owners)


class GateTests(unittest.TestCase):
    def test_paired_omission_recomputes_weighted_totals(self):
        a = dict(refog="a", true_positive=1, false_positive=0, false_negative=0, genes=2)
        b = dict(refog="b", true_positive=6, false_positive=0, false_negative=0, genes=4)
        old = dict(f_score=100, precision=100, recall=100, exact_refogs=2,
                   refogs=2, refog_records=[a, b])
        new = dict(old, f_score=80, recall=200/3, exact_refogs=1,
                   refog_records=[dict(b, true_positive=3, false_negative=3), a])
        result = sensitivity(old, new)
        self.assertTrue(result["rejected"])
        omitted = result["omissions"]
        self.assertEqual(omitted["recall"], dict(low=-50, high=0, below_margin=1))
        self.assertAlmostEqual(omitted["f_score"]["low"], -100/3)
        self.assertEqual(omitted["precision"]["below_margin"], 0)
        with self.assertRaisesRegex(ValueError, "Wrong aggregate"):
            sensitivity(old, dict(new, recall=75))

    def test_exact_boundary_and_per_family_direction(self):
        group = dict(refog="a", true_positive=5, false_positive=5, false_negative=5, genes=5)
        old = dict(f_score=50, precision=50, recall=50, exact_refogs=0, refogs=1, refog_records=[group])
        new = dict(old, f_score=49.5, refog_records=[dict(group,false_positive=6)])
        result = assessment(old,new)
        self.assertFalse(result["rejected"])
        self.assertEqual(result["per_group_f1"],{"decreased":1})
        self.assertTrue(assessment(old,dict(new,f_score=49.49))["rejected"])
        for data in ([],[group, group],[dict(group, refog="b")],[dict(group,genes=6)]):
            with self.assertRaises(ValueError):
                assessment(old,dict(new,refog_records=data))

    def test_rooted_clades_ignore_branch_lengths_and_order(self):
        with TemporaryDirectory() as folder:
            path = Path(folder)/"tree"
            path.write_text("((A:1,B:2),C);")
            expected = topology(path)
            path.write_text("(C,(B:3,A:2));")
            self.assertEqual(expected, topology(path))
            path.write_text("(B,(A,C));")
            self.assertNotEqual(expected, topology(path))
            path.write_text("(A,(A,C));")
            with self.assertRaises(ValueError):
                topology(path)
