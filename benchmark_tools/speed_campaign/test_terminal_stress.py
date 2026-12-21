from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from terminal_stress import perturb, transformed


class TerminalStressTests(unittest.TestCase):
    def test_lengths_and_repeatability(self):
        sequence = "ACDEFGHIKLMNPQRSTVWY"*5
        draws = [perturb(sequence, 10, str(k)) for k in range(50)]
        self.assertEqual(draws, [perturb(sequence, 10, str(k)) for k in range(50)])
        self.assertEqual({len(x) for x in draws}, {97, 103})
        self.assertTrue(all(set(x) <= set(sequence) for x in draws))
        self.assertTrue(perturb("M", 10, "x"))
        with self.assertRaises(ValueError):
            perturb("", 10, "x")

    def test_rebuild_perturbations_and_detect_drift(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"A.fasta"
            path.write_text(">abc\nACDEM\n>other\nFFGGHH\n")
            data = ("demo", {}, [dict(absolute_path=str(path), path="input/A.fasta")],
                    {"abc":"A", "other":"A"}, ["A"])
            out = Path(tmp)/"out"
            expected = transformed(data, 20, out)
            self.assertEqual(expected, transformed(data, 20, out, verify=True))
            (out/path.name).write_text(">abc\nFX")
            with self.assertRaises(ValueError):
                transformed(data, 20, out, verify=True)
