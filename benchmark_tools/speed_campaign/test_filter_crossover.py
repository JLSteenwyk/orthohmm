import unittest
from unittest.mock import patch

import numpy as np

from filter_crossover import SpeciesSequences, batches, compare, order, summarize


class CrossoverTest(unittest.TestCase):
    def test_balance(self):
        rows = [order(i) for i in range(4)]
        self.assertTrue(all(set(col) == set(range(4)) for col in zip(*rows)))
        adjacent = {(a,b) for row in rows for a,b in zip(row, row[1:])}
        self.assertEqual(len(adjacent), 12)

    def test_batches_preserve_sequences(self):
        ids = list(range(29))
        data = np.arange(58, dtype=np.uint8)
        seq = SpeciesSequences("a", ids, data, np.arange(0,58,2,dtype=np.int64),
                               np.full(29, 2, dtype=np.int32))
        seen = []
        for batch in batches(seq, 3, 8):
            for i, j in enumerate(batch.ids):
                np.testing.assert_array_equal(batch.get_sequence(i), data[2*j:2*j+2])
                seen.append(j)
        self.assertEqual(len(set(seen)), 24)
        for n, blocks in ((4,8), (2,5), (0,4)):
            with self.assertRaises(ValueError):
                list(batches(seq, n, blocks))

    @patch("filter_crossover.trial")
    def test_reference_order_and_disagreement(self, trial):
        def fake(arm, threads):
            return (np.array([2,3]), np.array([0,2])), dict(cpu=arm+1)
        trial.side_effect = fake
        rows = [compare(range(4), (), b, 1) for b in range(4)]
        result = summarize(rows)
        self.assertEqual([r["cpu_ratio"] for r in result], [2,3,4])
        self.assertEqual([r["paired_median"] for r in result], [2,3,4])
        with self.assertRaises(ValueError):
            summarize(rows[:3])
        rows[2]["order"] = rows[1]["order"]
        with self.assertRaises(ValueError):
            summarize(rows)
        trial.side_effect = [fake(2,1), ((np.array([3,2]), np.array([0,2])), dict(cpu=1))]
        with self.assertRaises(AssertionError):
            compare(range(4), (), 2, 1)
