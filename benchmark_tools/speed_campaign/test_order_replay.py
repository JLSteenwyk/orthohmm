import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from order_replay import canonical, partition, signature
from mafft_serial import options


class ReplayChecks(unittest.TestCase):
    def test_canonical_uses_filename_then_preserves_within_pair_order(self):
        with TemporaryDirectory() as directory:
            source = Path(directory)
            (source/"b.fa").write_text(">x description\nA\n")
            (source/"a.fa").write_text(">y\nC\n>z\nT\n")
            hits = [np.array(x) for x in ([0, 2, 1, 1, 2], [0, 1, 0, 2, 0], [1, 5, 3, 2, 4])]
            args = (source, ["b.fa", "a.fa"])
            result = canonical(hits, list("xyz"), np.array([0, 1, 1]), *args)
            np.testing.assert_array_equal(result[-1], [5, 2, 3, 4, 1])
            self.assertEqual(signature(result), signature(hits))
            with self.assertRaisesRegex(ValueError, "shared"):
                canonical(hits, list("xyz"), np.array([0, 0, 1]), *args)

    def test_joint_hit_permutations_preserve_multiplicity(self):
        hits = [np.array(x) for x in ([1, 1, 1], [3, 4, 4], [2., 5., 5.])]
        self.assertEqual(signature(hits), signature([a[::-1] for a in hits]))
        self.assertNotEqual(signature(hits), signature([a[:2] for a in hits]))
        self.assertNotEqual(signature(hits), signature([*hits[:2], hits[2][::-1]]))

    def test_partition_covers_all_ids_once(self):
        self.assertEqual(partition([[1, 0], [2]], 3), partition([[2], [0, 1]], 3))
        for invalid in ([[0, 2]], [[0, 1], [0, 2]], [[0, 1, 2], []]):
            with self.assertRaises(ValueError):
                partition(invalid, 3)

    def test_mafft_controls(self):
        opts = options("mafft", "input")
        for key, args in {"reference": ["--thread", "1"],
                          "quiet": ["--quiet", "--thread", "1"],
                          "serial": ["--thread", "0"],
                          "serial_progressive": ["--thread", "0", "--threadit", "1"]}.items():
            self.assertEqual(opts[key], ["mafft", *args, "--auto", "--anysymbol", "input"])
