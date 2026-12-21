from pathlib import Path
import unittest

from mafft_threads import argv


class PairwiseOnly(unittest.TestCase):
    def test_preserve_auto_and_iterative_thread_count(self):
        mafft = "/bin/mafft"
        tail = ["--auto", "--anysymbol", "input"]
        self.assertEqual(argv(mafft, Path("input"), 1), [mafft, "--thread", "1", *tail])
        self.assertEqual(argv(mafft, Path("input"), 4),
                         [mafft, "--thread", "4", "--threadtb", "1", "--threadit", "1", *tail])
        with self.assertRaises(ValueError):
            argv(mafft, Path("input"), 8)
