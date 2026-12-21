from types import SimpleNamespace
import unittest

import numpy as np

from expansion_trial import balanced, edge_hashes


class ExpansionChecks(unittest.TestCase):
    def test_balance_and_process_limits(self):
        self.assertEqual(balanced(32), [32, 16, 16, 32])
        self.assertEqual(balanced(4), [4, 2, 2, 4])
        for budget in (-2, 0, 1, 5):
            with self.assertRaises(ValueError):
                balanced(budget)

    def test_detect_each_graph_column_change(self):
        edges = SimpleNamespace(sources=np.array([1, 2]), targets=np.array([4, 5]),
                                weights=np.array([1.2, 0.5]))
        previous = edge_hashes(edges)
        for field in ("sources", "targets", "weights"):
            values = getattr(edges, field)
            old = values[0]
            values[0] = 0
            self.assertNotEqual(previous[field], edge_hashes(edges)[field])
            values[0] = old
            self.assertEqual(previous, edge_hashes(edges))
