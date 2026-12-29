import tempfile
from pathlib import Path
import unittest
import numpy as np

import ancestry_check as check
from test_proposals import design
import mixed_project as project
from mixed_project import risk


class RiskTests(unittest.TestCase):
    def test_plans(self):
        self.assertIn("risk_projection.py",project.driver())
        for mode in ("seq","phy"):
            plan = risk.policies(mode)
            self.assertEqual(len(plan),39)
            self.assertEqual(sum(r["eligible"] for r in plan.values()),36)
            for r in plan.values():
                self.assertAlmostEqual(r["t"]-r["b"],r["r"])
                self.assertAlmostEqual(r["t"]+r["b"],r["a"])

    def test_agreement(self):
        p = dict(mixed=np.array([.6,.7]),profile=np.array([.95,.15]))
        q = risk.evidence(p,np.array([True,False]),"agreement")
        np.testing.assert_array_equal(q,[.95,.15])

    def test_direction(self):
        self.assertTrue(risk.reliable([.90],[.10],.9))
        self.assertFalse(risk.reliable([.899],[],.90))
        self.assertFalse(risk.reliable([1.],[.11],.90))
        self.assertTrue(risk.reliable([.999],[],.98))
        self.assertFalse(risk.reliable([.05]+[1.]*50,[],.98))
        self.assertFalse(risk.reliable([],[.95]+[0.]*50,.98))
        with self.assertRaises(ValueError):
            risk.reliable([],[],.9)

    def test_veto(self):
        for guide in [(),([0,2,4],[1,3,5])]:
            d = design([0,1,2,3],[0,0,1,1],*guide)
            p = np.array([.05,.95,.06,.1,.94,.07])
            scores = dict(mixed=p,profile=p)
            blocks = risk.rules.prepare(d,"linked")
            methods = risk.policies(d.mode)
            with tempfile.TemporaryDirectory() as td:
                log = project.stream(Path(td),d,scores)
                with np.load(Path(td)/"test-artificial.npz",allow_pickle=False) as f:
                    products = dict(f)
            for i,row in enumerate(log):
                plan = methods[row["policy"]]
                one = risk.propose(d,blocks,scores,plan)
                np.testing.assert_array_equal(one.group,products["groups"][i])
                np.testing.assert_array_equal(one.events,products["events"][i])
                self.assertEqual(check.verify(d,blocks,one.group,one.events),row["replaced"])
                if plan["regime"]=="symmetric":
                    self.assertEqual(row["replaced"],int(plan["guard"]!=.98))
                if plan["guard"]==.98:
                    self.assertTrue((one.events==-2).all())
                    np.testing.assert_array_equal(one.group,d.group)
