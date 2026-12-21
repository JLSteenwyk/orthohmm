import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from evaluate_replay import assessment, topology


class GateTests(unittest.TestCase):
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
