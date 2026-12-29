from pathlib import Path
import unittest

import empirical_checks as check


class EmpiricalChecks(unittest.TestCase):
    def test_index(self):
        row = dict(key=0,mode="seq")
        self.assertEqual(check.index([row],["mode","key"]),{("seq",0):row})
        with self.assertRaisesRegex(ValueError,"Repeated"):
            check.index([row,row],["key","mode"])

    def test_paths(self):
        root = Path("study")
        paths = check.paths(root)
        self.assertEqual(len(set(paths)),10)
        self.assertEqual(paths[:8],[root/f"J028-audit-{i}" for i in range(8)])
        self.assertEqual(paths[8:],[root/"J029-seq",root/"J029-phy"])
        for name in ("mixed_stream.py","empirical_archive.py","empirical_metrics.py",
                     "mixed_stream_check.py","mixed_apply.py","empirical_checks.py"):
            self.assertIn(name,check.driver())

    def test_plan(self):
        self.assertEqual(check.ORDER,("ob","ygob","three","qfo"))
        self.assertEqual(check.MODES,("seq","phy"))
        self.assertEqual(set(check.ARMS),{"control","recovery"})
