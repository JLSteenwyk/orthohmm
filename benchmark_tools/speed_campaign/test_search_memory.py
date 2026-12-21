import unittest

import numpy as np

from search_memory import engine, prefix


class SearchPrefixTests(unittest.TestCase):
    def test_prefix_uses_only_the_requested_residues(self):
        db = engine.SpeciesSequences("q", ["a", "b", "c"], np.arange(12, dtype=np.uint8),
                                     np.array([0, 2, 8]), np.array([2, 6, 4], dtype=np.int32))
        part = prefix(db, 2)
        self.assertEqual(part.ids, ["a", "b"])
        self.assertEqual(len(part.flat_sequences), 8)
        np.testing.assert_array_equal(part.get_sequence(1), db.get_sequence(1))
        self.assertEqual(prefix(db, 100).num_sequences, 3)
        with self.assertRaises(ValueError):
            prefix(db, 0)
