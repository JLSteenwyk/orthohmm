import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

import nested_fit as n


class Exclusions(unittest.TestCase):
    def test_every_history_and_view(self):
        self.assertIn("nested_fit.py",n.driver())
        uses = []
        for h in range(4):
            train,test = n.mix.partition(h)
            route = n.routing(h)
            self.assertEqual(set(route),set(train))
            for k,idx in route.items():
                learned,scored = n.partition(idx)
                self.assertIn(k,scored)
                self.assertEqual(len(learned),8)
                self.assertFalse(set(test)&set(learned))
                self.assertTrue(set(test)<=set(scored))
                self.assertNotIn(k,learned)
                self.assertEqual(sum(len(n.cases.views(k)) for k in scored),20)
                self.assertIn(h,n.PAIRS[idx])
                uses.append(idx)
            self.assertEqual(len(n.route_paths(Path("/tmp"),h,"seq")),3)
        self.assertEqual(len(n.PAIRS),6)
        for idx in range(6):
            self.assertEqual(uses.count(idx),8)
            self.assertNotEqual(n.metadata(idx,"seq")["target"],n.metadata(idx,"phy")["target"])

    def test_wrong_fold(self):
        with self.assertRaises(ValueError):
            n.routing(4)
        for idx in (-1,6):
            with self.assertRaises(ValueError):
                n.partition(idx)
        wrong = n.partition(5)
        with patch.object(n,"partition",return_value=wrong):
            with self.assertRaisesRegex(ValueError,"Leaking"):
                n.routing(0)
        with patch.object(n,"PAIRS",((0,0),)):
            with self.assertRaises(ValueError):
                n.partition(0)

    def test_scores(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/"test.npy"
            np.save(p,[0.,.5,1.])
            self.assertEqual(list(n.read(p,3)),[0.,.5,1.])
            for bad in ([1.,0.],[-1.,0.,0.],[.5,np.nan,1.],[0.,0.,2.],
                        [0,0,1],[[.5],[0.],[1.]]):
                np.save(p,bad)
                with self.assertRaises(ValueError):
                    n.read(p,3)
