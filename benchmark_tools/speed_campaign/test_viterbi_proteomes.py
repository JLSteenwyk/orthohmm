from unittest import TestCase
from unittest.mock import patch

import numpy as np

from viterbi_proteomes import assemble, SpeciesSequences


class TestAssembly(TestCase):
    def test_order_per_query_and_all_candidates(self):
        query = SpeciesSequences("q", ["a", "b"], np.arange(7, dtype=np.uint8),
                                 np.array([0, 4]), np.array([4, 3]))
        target = SpeciesSequences("t", ["x", "y", "z"], np.arange(9, dtype=np.uint8),
                                  np.array([0, 5, 7]), np.array([5, 2, 2]))
        hits = np.array([0, 2, 1, 0, 1], dtype=np.int32)
        with patch("viterbi_proteomes.prefilter_candidates",
                   return_value=(hits, np.array([0, 3, 5]))):
            data = assemble(query, target)
        np.testing.assert_array_equal(data[-1], [[0, 2], [0, 1], [0, 0], [1, 1], [1, 0]])
        np.testing.assert_array_equal(data[3], query.offsets)
        with patch("viterbi_proteomes.prefilter_candidates", return_value=([], [])):
            with self.assertRaises(ValueError):
                assemble(query, target)
