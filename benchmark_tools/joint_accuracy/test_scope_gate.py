from dataclasses import replace
import unittest

import numpy as np

import scope_project as study
from scope_project import gate
from test_scope_examples import miniature


class Gate(unittest.TestCase):
    def test_grid(self):
        self.assertIn("scope_gate.py",study.driver())
        d,blocks,alt,p = miniature()
        ev = gate.evidence.collect(d,blocks,alt,p,p)
        for mode in ("seq","phy"):
            grid = gate.policies(mode)
            self.assertEqual(len(grid),24)
            self.assertEqual(sum(bool(row["model"]) for row in grid.values()),20)
        for name,r in gate.policies("seq").items():
            keep = gate.decide(ev,dict(equal=np.array([.8]),sqrt=np.array([.8])),r)
            self.assertEqual(keep[0],not r["model"] or r["cutoff"]<=.8)
            if r["veto"]:
                self.assertFalse(gate.decide(replace(ev,unopposed=np.array([False])),
                    dict(equal=np.array([1.]),sqrt=np.array([1.])),r)[0])
        plan = gate.policies("seq")["sqrt_60_plain"]
        for q in (np.array([np.nan]), np.array([]), np.array([1.01])):
            with self.assertRaises(ValueError):
                gate.decide(ev,dict(sqrt=q),plan)
        with self.assertRaises(ValueError):
            gate.decide(ev,{},dict(plan,cutoff=.01))

    def test_revert(self):
        d,blocks,alt,p = miniature()
        plan = study.ex.project.policies("seq")["mean_combined_20_plain"]
        alt = gate.assignment.propose(d,blocks,p,plan["t"],plan["b"])
        self.assertEqual(alt.replacements,1)
        ev = gate.evidence.collect(d,blocks,alt,p,p)
        vals = gate.gains(d,blocks,alt,p,plan,ev)
        for keep in (False,True):
            result = gate.project(d,blocks,alt,ev,vals,np.array([keep]))
            np.testing.assert_array_equal(result.group,alt.group if keep else d.group)
            np.testing.assert_array_equal(result.events,alt.events if keep else np.full(3,-2))
            self.assertEqual(result.gain,alt.gain if keep else 0.)
        with self.assertRaises(ValueError):
            gate.project(d,blocks,alt,ev,vals,np.array([],bool))
        with self.assertRaises(ValueError):
            gate.gains(d,blocks,replace(alt,gain=alt.gain+.01),p,plan,ev)
