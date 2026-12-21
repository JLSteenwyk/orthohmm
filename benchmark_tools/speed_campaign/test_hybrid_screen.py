from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from hybrid_screen import eligible, groups, owners


class TestHybrid(unittest.TestCase):
    def test_fixed_cutoffs(self):
        self.assertTrue(eligible(17, 8192))
        self.assertFalse(eligible(16, 8192))
        self.assertFalse(eligible(17, 8193))

    def test_local_constraints(self):
        with self.assertRaisesRegex(ValueError, "Nonlocal"):
            owners([("a", "b"), ("c",)], [dict(source_genes=["a"], target_genes=["b", "c"])])
        with self.assertRaisesRegex(ValueError, "Repeated"):
            owners([("a", "a")], [])

    def test_exact_coverage(self):
        owner = owners([("a", "b"), ("c",)], [dict(source_genes=["a"], target_genes=["b"])])
        with TemporaryDirectory() as folder:
            path = Path(folder)/"groups"
            path.write_text("a\nb\nc\n")
            self.assertEqual(groups(path, owner)["Family0000000"], [("a",), ("b",)])
            for text in ("a b\n", "a\nb c\n", "a a b\nc\n", "a b\nc\nb\n"):
                path.write_text(text)
                with self.assertRaises(ValueError):
                    groups(path, owner)
