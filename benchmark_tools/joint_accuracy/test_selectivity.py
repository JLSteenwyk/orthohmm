import unittest
import numpy as np

import selectivity as s


class Selectivity(unittest.TestCase):
    def test_coarsening(self):
        a = np.array([0,0,1,1,2,3,4])
        b = np.array([0,2,2,3,4,4,8])
        z = s.combine(a,b)
        np.testing.assert_array_equal(z,[0,0,0,0,4,4,6])
        np.testing.assert_array_equal(s.combine(b,a),z)
        with self.assertRaises(ValueError):
            s.combine(a,b[:-1])

    def test_conflict(self):
        p = np.array([.95,.5,.45,.7,.65,.23])
        q = np.array([.1,.96,.47,.45,.54,.82])
        expected = ["strong_opposition","strong_opposition","both_oppose","second_opposes",
                    "neither_opposes","profile_opposes"]
        self.assertEqual(list(s.categories(np.array([1,1,0,0,0,0]),p,q)),expected)
        self.assertIn("selectivity.py",s.driver())

    def test_buckets(self):
        options = {(1,0,0,4):"clean",(2,1,1,1):"nonworse_with_swaps",(2,2,3,0):"worse_both",
                   (1,5,1,3):"gains_fp",(1,1,2,3):"loses_tp"}
        for counts,label in options.items():
            self.assertEqual(s.buckets(dict(zip(s.FIELDS,counts))),label)
        old = np.array([0,0,0,0,1,1],bool)
        truth = np.array([1,0,0,0,1,0],bool)
        same = np.array([1,1,1,0,1,1],bool)
        founder = np.array([1,1,0,0,1,0],bool)
        out = s.movement(np.ones(len(old),bool),old,truth,founder,same)
        self.assertEqual(list(out.values()),[1,3,1,1,1,1,1])
        with self.assertRaisesRegex(ValueError,"Unreconciled"):
            s.checked([],out)
