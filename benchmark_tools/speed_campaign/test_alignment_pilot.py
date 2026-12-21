from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from alignment_pilot import command, sample, validate


class AlignmentChecks(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_size_midpoints_and_balanced_counts(self):
        for i in reversed(range(12)):
            (self.root / f"Family{i:02}.faa").write_bytes(b"A" * i)
        self.assertEqual([p.stat().st_size for p in sample(self.root, 6)],
                         [1, 3, 5, 7, 9, 11])
        for n in (0, 4, 7, 18):
            with self.assertRaises(ValueError):
                sample(self.root, n)

    def test_allow_reorder_but_not_missing_or_changed_residues(self):
        path = self.root / "ali"
        original = {"A": "LK", "B": "G"}
        path.write_text(">B\ng-\n>A\nlk\n")
        self.assertEqual(validate(original, path), 2)
        for bad in (">A\nLK\n", ">A\nLK\n>B\nA-\n", ">A\nLK\n>B\nG\n"):
            path.write_text(bad)
            with self.assertRaises(ValueError):
                validate(original, path)

    def test_commands(self):
        tools = {"mafft": "mafft", "famsa": "famsa"}
        self.assertIn("--auto", command("mafft", tools, self.root))
        self.assertNotIn("--auto", command("fast_mafft", tools, self.root))
        self.assertEqual(command("famsa", tools, self.root),
                         ["famsa", "-t", "1", str(self.root), "STDOUT"])
        with self.assertRaises(ValueError):
            command("unknown", tools, self.root)
