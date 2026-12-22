import itertools
import random
from types import SimpleNamespace
import unittest

from adaptive_refinement import route, select, summarize


class AdaptiveRefinementTests(unittest.TestCase):
    def setUp(self):
        self.seq = "".join(random.Random(244).choices("ACDEFGHIKLMNPQRSTVWY", k=100))

    def test_length_and_count_thresholds(self):
        s = self.seq
        self.assertEqual(route([s, s]), "size")
        self.assertEqual(route([s] * 33), "size")
        self.assertEqual(route([s] * 32), "progressive")
        self.assertEqual(route([s[:49]] * 3), "length")
        self.assertEqual(route([s[:50]] * 3), "progressive")
        self.assertEqual(route([s, s.lower(), s[:90]]), "progressive")
        self.assertEqual(route([s, s, s[:89]]), "length")

    def test_reject_unusual_or_repetitive_input(self):
        for char in "XU*-":
            self.assertEqual(route([self.seq, self.seq, self.seq[1:]+char]), "alphabet")
        self.assertEqual(route(["AC" * 50] * 3), "complexity")

    def test_each_pair_not_only_anchor(self):
        a, b = self.seq, self.seq[::-1]
        bridge = a[:50]+b[:50]
        self.assertEqual(route([a, bridge, a]), "progressive")
        self.assertEqual(route([b, bridge, b]), "progressive")
        for seqs in itertools.permutations([bridge, a, b]):
            self.assertEqual(route(seqs), "similarity")

    def test_selection_is_stable_and_bounded(self):
        self.assertEqual(select([]), [])
        tasks = [SimpleNamespace(name=str(i), residues=i) for i in range(96)]
        self.assertEqual(select(reversed(tasks)), tasks[1::2])
        self.assertEqual(select(tasks[:13]), tasks[:13])

    def test_conservative_gate_and_order(self):
        meta = dict(selected=["a"], size=12, eligible_s=10, selection_s=3, external_s=100)
        arms = ["control", "progressive"]
        runs = {arm: dict(msa="same", alignment=dict(cpu=t, wall=t), tree=dict(cpu=1, wall=1))
                for arm, t in zip(arms, [3, 1])}
        rows = [dict(name="a", runs=runs, order=arms, lost=0, added=0, same_groups=True)]
        self.assertAlmostEqual(summarize(meta, rows)["projected_savings"], .02)
        self.assertFalse(summarize(meta, rows)["qualifies"])
        self.assertTrue(summarize(dict(meta, size=4), rows)["qualifies"])
        self.assertFalse(summarize(dict(meta, selected=[]), [])["qualifies"])
        runs["progressive"]["alignment"]["cpu"] = 3
        self.assertFalse(summarize(dict(meta, size=4), rows)["qualifies"])
        with self.assertRaises(ValueError):
            summarize(meta, [])
        with self.assertRaises(ValueError):
            summarize(meta, [dict(rows[0], order=arms[::-1])])
